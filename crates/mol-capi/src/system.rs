//! Read-only topology and force-field parameters of an engine system.

use std::collections::HashMap;
use std::ffi::{c_char, CString};
use std::mem::offset_of;
use std::path::PathBuf;
use std::sync::Arc;

use molecular_sdk::{
    load_parameters, structure_metadata, AtomId, BoundaryCondition, Cell, CombinationRule,
    ForceSwitch, Frame, Length, LoadedSystem, LongRangeElectrostatics, MolError, MolResult,
    PotentialSwitch, PotentialTerm, StructureMetadata, SystemLoadOptions, VirtualSiteGeometry,
};

use crate::error::{argument, c_string, guard};
use crate::frame::{cell_argument, mol_frame, write_cell};
use crate::structure::mol_structure;
use crate::{array, clear, handle, path_argument, release, sized_options, store};

pub const MOL_UNKNOWN: i32 = -1;

pub const MOL_COMBINE_LORENTZ_BERTHELOT: i32 = 0;
pub const MOL_COMBINE_GEOMETRIC: i32 = 1;
pub const MOL_COMBINE_C6C12_GEOMETRIC: i32 = 2;

pub const MOL_BOUNDARY_NONPERIODIC: i32 = 0;
pub const MOL_BOUNDARY_PERIODIC: i32 = 1;

pub const MOL_ELECTROSTATICS_NO_CUTOFF: i32 = 0;
pub const MOL_ELECTROSTATICS_CUTOFF: i32 = 1;
pub const MOL_ELECTROSTATICS_REACTION_FIELD: i32 = 2;
pub const MOL_ELECTROSTATICS_PME: i32 = 3;

pub const MOL_MODIFIER_NONE: i32 = 0;
pub const MOL_MODIFIER_POTENTIAL_SHIFT: i32 = 1;
pub const MOL_MODIFIER_POTENTIAL_SWITCH: i32 = 2;
pub const MOL_MODIFIER_FORCE_SWITCH: i32 = 3;

pub const MOL_SITE_LINEAR: i32 = 0;
pub const MOL_SITE_OUT_OF_PLANE: i32 = 1;
pub const MOL_SITE_LOCAL_FRAME: i32 = 2;

/// Extensible through `struct_size`: later versions only append fields.
#[allow(non_camel_case_types)]
#[repr(C)]
pub struct mol_system_options {
    pub struct_size: usize,
    pub coordinates: *const c_char,
    pub mdp: *const c_char,
    pub include_directories: *const *const c_char,
    pub include_directory_count: usize,
    pub charmm_parameters: *const *const c_char,
    pub charmm_parameter_count: usize,
    pub restraint_coordinates: *const c_char,
    pub cell_vectors_nm: *const [f64; 9],
    pub dihedral_tables: *const *const c_char,
    pub dihedral_table_count: usize,
}

/// Missing numbers are NaN, missing counts zero, missing choices
/// [`MOL_UNKNOWN`].
#[allow(non_camel_case_types)]
#[repr(C)]
#[derive(Debug, Clone, Copy)]
pub struct mol_system_settings {
    pub struct_size: usize,
    pub combination_rule: i32,
    pub boundary: i32,
    pub electrostatics: i32,
    pub lj_modifier: i32,
    pub coulomb_modifier: i32,
    pub pme_order: u32,
    pub pme_grid: [u32; 3],
    pub cutoff_nm: f64,
    pub switch_distance_nm: f64,
    pub dielectric: f64,
    pub reaction_field_dielectric: f64,
    pub pme_beta_per_nm: f64,
    pub pme_grid_spacing_nm: f64,
}

#[allow(non_camel_case_types)]
#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct mol_pair_exception {
    pub atoms: [u32; 2],
    pub charge_product_e2: f64,
    pub sigma_nm: f64,
    pub epsilon_kj_per_mol: f64,
}

#[allow(non_camel_case_types)]
#[repr(C)]
pub struct mol_virtual_site {
    pub atom: u32,
    pub kind: i32,
    pub parent_count: usize,
    pub parents: *const u32,
    pub weights: *const f64,
    pub cross_per_nm: f64,
}

/// Axes of a [`MOL_SITE_LOCAL_FRAME`] site.
#[allow(non_camel_case_types)]
#[repr(C)]
pub struct mol_site_frame {
    pub x_weights: *const f64,
    pub y_weights: *const f64,
    pub position_nm: [f64; 3],
}

struct SiteFrame {
    x: Vec<f64>,
    y: Vec<f64>,
    position_nm: [f64; 3],
}

struct Site {
    atom: u32,
    kind: i32,
    parents: Vec<u32>,
    weights: Vec<f64>,
    cross_per_nm: f64,
    frame: Option<SiteFrame>,
}

/// Everything is laid out for C when the system is opened, so accessors only
/// hand out pointers.
#[allow(non_camel_case_types)]
pub struct mol_system {
    metadata: StructureMetadata,
    coordinates: Option<Arc<Frame>>,
    cell: Option<Cell>,
    warnings: Vec<CString>,
    settings: mol_system_settings,
    charges: Vec<f64>,
    lj_types: Vec<u32>,
    lj_type_count: usize,
    lj_sigma: Vec<f64>,
    lj_epsilon: Vec<f64>,
    bonds: Vec<[u32; 2]>,
    constraints: Vec<[u32; 2]>,
    constraint_lengths: Vec<f64>,
    exclusions: Vec<[u32; 2]>,
    exceptions: Vec<mol_pair_exception>,
    virtual_sites: Vec<Site>,
}

fn ordered(first: AtomId, second: AtomId) -> [u32; 2] {
    [first.min(second).raw(), first.max(second).raw()]
}

fn settings_of(system: &LoadedSystem) -> mol_system_settings {
    let settings = &system.hamiltonian.settings;
    let pme = settings.pme.unwrap_or_default();
    let length = |value: Option<Length>| value.map_or(f64::NAN, Length::as_nm);
    let number = |value: Option<f64>| value.unwrap_or(f64::NAN);
    // Files without run settings leave the modifiers at their defaults, which
    // says nothing about how the system is simulated.
    let known = settings.long_range_electrostatics != LongRangeElectrostatics::Unknown;
    let modifier = |potential: PotentialSwitch, force: ForceSwitch| match (known, force, potential)
    {
        (false, _, _) => MOL_UNKNOWN,
        (true, ForceSwitch::Switch, _) => MOL_MODIFIER_FORCE_SWITCH,
        (true, ForceSwitch::None, PotentialSwitch::None) => MOL_MODIFIER_NONE,
        (true, ForceSwitch::None, PotentialSwitch::Shift) => MOL_MODIFIER_POTENTIAL_SHIFT,
        (true, ForceSwitch::None, PotentialSwitch::Switch) => MOL_MODIFIER_POTENTIAL_SWITCH,
    };
    mol_system_settings {
        struct_size: size_of::<mol_system_settings>(),
        combination_rule: match system.hamiltonian.nonbonded.combination_rule {
            CombinationRule::LorentzBerthelot => MOL_COMBINE_LORENTZ_BERTHELOT,
            CombinationRule::Geometric => MOL_COMBINE_GEOMETRIC,
            CombinationRule::C6C12Geometric => MOL_COMBINE_C6C12_GEOMETRIC,
        },
        boundary: match settings.boundary {
            BoundaryCondition::Unknown => MOL_UNKNOWN,
            BoundaryCondition::NonPeriodic => MOL_BOUNDARY_NONPERIODIC,
            BoundaryCondition::Periodic => MOL_BOUNDARY_PERIODIC,
        },
        electrostatics: match settings.long_range_electrostatics {
            LongRangeElectrostatics::Unknown => MOL_UNKNOWN,
            LongRangeElectrostatics::None => MOL_ELECTROSTATICS_NO_CUTOFF,
            LongRangeElectrostatics::Cutoff => MOL_ELECTROSTATICS_CUTOFF,
            LongRangeElectrostatics::ReactionField => MOL_ELECTROSTATICS_REACTION_FIELD,
            LongRangeElectrostatics::Pme => MOL_ELECTROSTATICS_PME,
        },
        lj_modifier: modifier(settings.lj_potential_switch, settings.force_switch),
        coulomb_modifier: modifier(settings.coulomb_potential_switch, ForceSwitch::None),
        pme_order: pme.interpolation_order.unwrap_or(0),
        pme_grid: [pme.nx, pme.ny, pme.nz].map(|size| size.unwrap_or(0)),
        cutoff_nm: length(settings.cutoff),
        switch_distance_nm: length(settings.switch_distance),
        dielectric: number(settings.dielectric_constant),
        reaction_field_dielectric: number(settings.reaction_field_dielectric_constant),
        pme_beta_per_nm: number(pme.beta_per_nm),
        pme_grid_spacing_nm: number(pme.fourier_spacing_nm),
    }
}

/// Parameters in effect for each exception pair. Readers write them as
/// explicit terms with every scale factor applied and leave out terms that
/// are zero.
fn exceptions_of(system: &LoadedSystem) -> Vec<mol_pair_exception> {
    let mut coulomb = HashMap::new();
    let mut lj = HashMap::new();
    for term in &system.hamiltonian.terms {
        match term {
            PotentialTerm::NonbondedCoulomb {
                atoms: [first, second],
                charge_product_e2,
                ..
            } => {
                *coulomb.entry(ordered(*first, *second)).or_insert(0.0) += charge_product_e2;
            }
            PotentialTerm::NonbondedLj126 {
                atoms: [first, second],
                sigma,
                epsilon_kj_per_mol,
                ..
            } => {
                lj.insert(
                    ordered(*first, *second),
                    (sigma.as_nm(), *epsilon_kj_per_mol),
                );
            }
            _ => {}
        }
    }
    let mut exceptions = system
        .topology
        .exceptions
        .iter()
        .map(|pair| {
            let atoms = ordered(pair.first, pair.second);
            let (sigma_nm, epsilon_kj_per_mol) = lj
                .get(&atoms)
                .copied()
                .unwrap_or((pair.lj_sigma.map_or(0.0, Length::as_nm), 0.0));
            mol_pair_exception {
                atoms,
                charge_product_e2: coulomb.get(&atoms).copied().unwrap_or(0.0),
                sigma_nm,
                epsilon_kj_per_mol,
            }
        })
        .collect::<Vec<_>>();
    exceptions.sort_unstable_by_key(|pair| pair.atoms);
    exceptions
}

impl mol_system {
    fn new(mut system: LoadedSystem) -> MolResult<Self> {
        system.topology.simplify_rigid_virtual_sites();
        let settings = settings_of(&system);
        let exceptions = exceptions_of(&system);
        let topology = &system.topology;
        let mut exclusions = topology
            .exclusions
            .iter()
            .map(|pair| ordered(pair.first, pair.second))
            .collect::<Vec<_>>();
        exclusions.sort_unstable();
        let virtual_sites = topology
            .virtual_sites
            .iter()
            .map(|site| {
                let (kind, weights, cross_per_nm) = match &site.geometry {
                    VirtualSiteGeometry::Linear { weights } => {
                        (MOL_SITE_LINEAR, weights.clone(), 0.0)
                    }
                    VirtualSiteGeometry::OutOfPlane {
                        weights,
                        cross_coefficient,
                    } => (MOL_SITE_OUT_OF_PLANE, weights.to_vec(), *cross_coefficient),
                    VirtualSiteGeometry::LocalFrame { origin, .. } => {
                        (MOL_SITE_LOCAL_FRAME, origin.clone(), 0.0)
                    }
                };
                Site {
                    atom: site.atom.raw(),
                    kind,
                    parents: site.parents.iter().map(|parent| parent.raw()).collect(),
                    weights,
                    cross_per_nm,
                    frame: match &site.geometry {
                        VirtualSiteGeometry::LocalFrame {
                            x, y, position_nm, ..
                        } => Some(SiteFrame {
                            x: x.clone(),
                            y: y.clone(),
                            position_nm: *position_nm,
                        }),
                        _ => None,
                    },
                }
            })
            .collect();

        let mut lj_types = Vec::new();
        let mut lj_sigma = Vec::new();
        let mut lj_epsilon = Vec::new();
        let mut lj_type_count = 0;
        let mut charges = Vec::new();
        if let Some(pairwise) = system.hamiltonian.pairwise {
            lj_type_count = pairwise.type_count;
            for first in 0..lj_type_count {
                for second in 0..lj_type_count {
                    let pair = pairwise
                        .lj_parameters(first, second)
                        .ok_or_else(|| MolError::invalid("Lennard-Jones table is incomplete"))?;
                    lj_sigma.push(pair.sigma.as_nm());
                    lj_epsilon.push(pair.epsilon_kj_per_mol);
                }
            }
            lj_types = pairwise
                .type_indexes
                .iter()
                .map(|index| {
                    u32::try_from(*index)
                        .map_err(|_| MolError::invalid("too many Lennard-Jones types"))
                })
                .collect::<MolResult<_>>()?;
            charges = pairwise.charges_e;
        }
        Ok(Self {
            metadata: structure_metadata(&system.structure),
            coordinates: system.coordinates.map(Arc::new),
            cell: system.cell,
            warnings: system.warnings.iter().map(|text| c_string(text)).collect(),
            settings,
            charges,
            lj_types,
            lj_type_count,
            lj_sigma,
            lj_epsilon,
            bonds: system
                .structure
                .bonds
                .iter()
                .map(|bond| ordered(bond.first, bond.second))
                .collect(),
            constraints: topology
                .constraints
                .iter()
                .map(|constraint| ordered(constraint.atoms[0], constraint.atoms[1]))
                .collect(),
            constraint_lengths: topology
                .constraints
                .iter()
                .map(|constraint| constraint.distance.as_nm())
                .collect(),
            exclusions,
            exceptions,
            virtual_sites,
        })
    }
}

/// # Safety
/// `path` must be null or a terminated string.
pub(crate) unsafe fn optional_path(path: *const c_char) -> MolResult<Option<PathBuf>> {
    if path.is_null() {
        return Ok(None);
    }
    // SAFETY: forwarded from the caller.
    unsafe { path_argument(path) }.map(Some)
}

/// # Safety
/// `paths` must be null or hold `count` terminated strings.
unsafe fn path_list(
    paths: *const *const c_char,
    count: usize,
    name: &str,
) -> MolResult<Vec<PathBuf>> {
    // SAFETY: forwarded from the caller.
    unsafe { array(paths, count, name) }?
        .iter()
        // SAFETY: every entry is a terminated string according to the caller.
        .map(|path| unsafe { path_argument(*path) })
        .collect()
}

/// Coordinates and load options of a system.
///
/// # Safety
/// `options` must be null or initialized according to the header.
pub(crate) unsafe fn load_options(
    options: *const mol_system_options,
) -> MolResult<(Option<PathBuf>, SystemLoadOptions)> {
    let mut load = SystemLoadOptions::default();
    // SAFETY: forwarded from the caller; the first version of the struct ended
    // before the restraint coordinates.
    let options = unsafe {
        sized_options(
            options,
            offset_of!(mol_system_options, restraint_coordinates),
            "mol_system_options",
        )
    }?;
    let Some(options) = options else {
        return Ok((None, load));
    };
    // SAFETY: the header requires null or terminated strings, arrays of the
    // stated length, and nine values for the cell.
    unsafe {
        load.mdp = optional_path(options.mdp)?;
        load.gromacs.include_roots = path_list(
            options.include_directories,
            options.include_directory_count,
            "include_directories",
        )?;
        load.charmm_parameters = path_list(
            options.charmm_parameters,
            options.charmm_parameter_count,
            "charmm_parameters",
        )?;
        load.restraint_coordinates = optional_path(options.restraint_coordinates)?;
        load.dihedral_tables = path_list(
            options.dihedral_tables,
            options.dihedral_table_count,
            "dihedral_tables",
        )?;
        load.cell = options
            .cell_vectors_nm
            .as_ref()
            .map(|vectors| cell_argument(vectors, std::ptr::null()))
            .transpose()?;
        Ok((optional_path(options.coordinates)?, load))
    }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_open(
    path: *const c_char,
    options: *const mol_system_options,
    out: *mut *mut mol_system,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a terminated string.
        let path = unsafe { path_argument(path) }?;
        // SAFETY: the header requires null or initialized options.
        let (coordinates, load) = unsafe { load_options(options) }?;
        let system = load_parameters(&path, coordinates.as_deref(), &load)?;
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, mol_system::new(system)?) };
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_free(system: *mut mol_system) {
    // SAFETY: the header requires a live handle that is not used again.
    unsafe { release(system) };
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_particle_count(system: *const mol_system) -> usize {
    // SAFETY: the header requires null or a live handle.
    unsafe { system.as_ref() }.map_or(0, |system| system.metadata.particles.len())
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_structure(
    system: *const mol_system,
    out: *mut *mut mol_structure,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle.
        let system = unsafe { handle(system, "system") }?;
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, mol_structure::new(system.metadata.clone())) };
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_frame(
    system: *const mol_system,
    out: *mut *mut mol_frame,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle.
        if let Some(frame) = &unsafe { handle(system, "system") }?.coordinates {
            let frame = Arc::clone(frame);
            // SAFETY: `out` was checked by `clear`.
            unsafe { store(out, mol_frame { frame }) };
        }
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_cell(
    system: *const mol_system,
    vectors_nm: *mut [f64; 9],
    periodic: *mut [i32; 3],
) -> bool {
    // SAFETY: the header requires null or a live handle, and null or writable
    // arrays of nine and three values.
    unsafe {
        write_cell(
            system.as_ref().and_then(|system| system.cell.as_ref()),
            vectors_nm,
            periodic,
        )
    }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_warning(
    system: *const mol_system,
    index: usize,
) -> *const c_char {
    // SAFETY: the header requires null or a live handle.
    unsafe { system.as_ref() }
        .and_then(|system| system.warnings.get(index))
        .map_or(std::ptr::null(), |text| text.as_ptr())
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_get_settings(
    system: *const mol_system,
    out: *mut mol_system_settings,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle.
        let system = unsafe { handle(system, "system") }?;
        if out.is_null() {
            return Err(argument("output pointer must not be null"));
        }
        // SAFETY: non-null, with an initialized size according to the header;
        // the other fields are not read.
        let struct_size = unsafe { (&raw const (*out).struct_size).read() };
        if struct_size < size_of::<mol_system_settings>() {
            return Err(argument("mol_system_settings.struct_size is not set"));
        }
        // SAFETY: non-null and writable for the size checked above.
        unsafe {
            out.write(mol_system_settings {
                struct_size,
                ..system.settings
            });
        }
        Ok(())
    })
}

/// Pointer to the first element, or null when there is none.
pub(crate) fn first<T>(values: &[T]) -> *const T {
    if values.is_empty() {
        std::ptr::null()
    } else {
        values.as_ptr()
    }
}

/// Returns a list and its length.
///
/// # Safety
/// `system` must be null or live; `count` must be null or writable.
unsafe fn list<T>(
    system: *const mol_system,
    count: *mut usize,
    values: impl FnOnce(&mol_system) -> &[T],
) -> *const T {
    // SAFETY: forwarded from the caller.
    let values = unsafe { system.as_ref() }.map_or(&[][..], values);
    if !count.is_null() {
        // SAFETY: non-null and writable according to the caller.
        unsafe { count.write(values.len()) };
    }
    first(values)
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_charges(system: *const mol_system) -> *const f64 {
    // SAFETY: the header requires null or a live handle.
    unsafe { list(system, std::ptr::null_mut(), |system| &system.charges) }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_lj_types(system: *const mol_system) -> *const u32 {
    // SAFETY: the header requires null or a live handle.
    unsafe { list(system, std::ptr::null_mut(), |system| &system.lj_types) }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_lj_type_count(system: *const mol_system) -> usize {
    // SAFETY: the header requires null or a live handle.
    unsafe { system.as_ref() }.map_or(0, |system| system.lj_type_count)
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_lj_sigma(system: *const mol_system) -> *const f64 {
    // SAFETY: the header requires null or a live handle.
    unsafe { list(system, std::ptr::null_mut(), |system| &system.lj_sigma) }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_lj_epsilon(system: *const mol_system) -> *const f64 {
    // SAFETY: the header requires null or a live handle.
    unsafe { list(system, std::ptr::null_mut(), |system| &system.lj_epsilon) }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_bonds(
    system: *const mol_system,
    count: *mut usize,
) -> *const u32 {
    // SAFETY: the header requires null or a live handle and a writable count.
    unsafe { list(system, count, |system| &system.bonds) }.cast()
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_constraints(
    system: *const mol_system,
    count: *mut usize,
) -> *const u32 {
    // SAFETY: the header requires null or a live handle and a writable count.
    unsafe { list(system, count, |system| &system.constraints) }.cast()
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_constraint_lengths(
    system: *const mol_system,
    count: *mut usize,
) -> *const f64 {
    // SAFETY: the header requires null or a live handle and a writable count.
    unsafe { list(system, count, |system| &system.constraint_lengths) }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_exclusions(
    system: *const mol_system,
    count: *mut usize,
) -> *const u32 {
    // SAFETY: the header requires null or a live handle and a writable count.
    unsafe { list(system, count, |system| &system.exclusions) }.cast()
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_exceptions(
    system: *const mol_system,
    count: *mut usize,
) -> *const mol_pair_exception {
    // SAFETY: the header requires null or a live handle and a writable count.
    unsafe { list(system, count, |system| &system.exceptions) }
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_virtual_site_count(system: *const mol_system) -> usize {
    // SAFETY: the header requires null or a live handle.
    unsafe { system.as_ref() }.map_or(0, |system| system.virtual_sites.len())
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_virtual_site(
    system: *const mol_system,
    index: usize,
    out: *mut mol_virtual_site,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle.
        let system = unsafe { handle(system, "system") }?;
        if out.is_null() {
            return Err(argument("output pointer must not be null"));
        }
        let site = system
            .virtual_sites
            .get(index)
            .ok_or_else(|| argument("virtual-site index is out of bounds"))?;
        // SAFETY: non-null and writable according to the header.
        unsafe {
            out.write(mol_virtual_site {
                atom: site.atom,
                kind: site.kind,
                parent_count: site.parents.len(),
                parents: first(&site.parents),
                weights: first(&site.weights),
                cross_per_nm: site.cross_per_nm,
            });
        }
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_system_virtual_site_frame(
    system: *const mol_system,
    index: usize,
    out: *mut mol_site_frame,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle.
        let system = unsafe { handle(system, "system") }?;
        if out.is_null() {
            return Err(argument("output pointer must not be null"));
        }
        let frame = system
            .virtual_sites
            .get(index)
            .ok_or_else(|| argument("virtual-site index is out of bounds"))?
            .frame
            .as_ref()
            .ok_or_else(|| argument("the virtual site has no local frame"))?;
        // SAFETY: non-null and writable according to the header.
        unsafe {
            out.write(mol_site_frame {
                x_weights: first(&frame.x),
                y_weights: first(&frame.y),
                position_nm: frame.position_nm,
            });
        }
        Ok(())
    })
}
