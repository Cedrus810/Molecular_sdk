//! Conversion of engine systems from file to file.

use std::ffi::{c_char, CString};
use std::fs;
use std::mem::offset_of;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use molecular_sdk::{
    dihedral_table_paths, load_system, prepare_conversion, write_prepared_files, ConstraintMode,
    ConversionOptions, ConversionPolicy, GromacsMethod, LossKind, MolError, MolResult,
    OpenMmMethod, PreparedConversion, SystemFormat, SystemOutputPaths,
};

use crate::error::{argument, c_string, guard};
use crate::system::{first, load_options, mol_system_options, optional_path};
use crate::{array, clear, path_argument, release, sized_options, store, text_argument};

pub const MOL_METHOD_DEFAULT: i32 = 0;
pub const MOL_METHOD_NO_CUTOFF: i32 = 1;
pub const MOL_METHOD_CUTOFF: i32 = 2;
pub const MOL_METHOD_REACTION_FIELD: i32 = 3;
pub const MOL_METHOD_PME: i32 = 4;

pub const MOL_CONSTRAINTS_NONE: i32 = 0;
pub const MOL_CONSTRAINTS_H_BONDS: i32 = 1;

/// Extensible through `struct_size`: later versions only append fields.
#[allow(non_camel_case_types)]
#[repr(C)]
pub struct mol_convert_options {
    pub struct_size: usize,
    pub input: *const mol_system_options,
    pub output_coordinates: *const c_char,
    pub output_mdp: *const c_char,
    pub output_restraint_coordinates: *const c_char,
    pub allowed_losses: *const *const c_char,
    pub allowed_loss_count: usize,
    pub method: i32,
    pub constraints: i32,
    pub cutoff_nm: f64,
    pub reaction_field_dielectric: f64,
    pub output_table_prefix: *const c_char,
}

#[allow(non_camel_case_types)]
pub struct mol_conversion {
    report: CString,
    warnings: Vec<CString>,
    atom_order: Vec<usize>,
}

/// Files that appear under their own names only when all of them are complete.
#[derive(Default)]
struct Outputs {
    files: Vec<(PathBuf, PathBuf)>,
}

impl Outputs {
    /// Name to write the content of `path` to.
    fn add(&mut self, path: PathBuf) -> MolResult<PathBuf> {
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        if path.exists() {
            return Err(MolError::io(format!(
                "output already exists: {}",
                path.display()
            )));
        }
        if self.files.iter().any(|(_, other)| *other == path) {
            return Err(argument("two outputs have the same path"));
        }
        let name = path
            .file_name()
            .ok_or_else(|| argument("output path must include a file name"))?;
        let temporary = path.with_file_name(format!(
            ".{}.{}.{}.tmp",
            name.to_string_lossy(),
            std::process::id(),
            COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        self.files.push((temporary.clone(), path));
        Ok(temporary)
    }

    fn commit(self) -> MolResult<()> {
        for (index, (temporary, path)) in self.files.iter().enumerate() {
            // A link, unlike a rename, never replaces a file.
            if let Err(error) = fs::hard_link(temporary, path) {
                for (_, done) in &self.files[..index] {
                    let _ = fs::remove_file(done);
                }
                return Err(MolError::io(format!(
                    "cannot create {}: {error}",
                    path.display()
                )));
            }
        }
        Ok(())
    }
}

impl Drop for Outputs {
    fn drop(&mut self) {
        for (temporary, _) in &self.files {
            let _ = fs::remove_file(temporary);
        }
    }
}

fn system_format(path: &Path) -> MolResult<SystemFormat> {
    SystemFormat::from_path(path).ok_or_else(|| {
        MolError::unsupported(format!("{} is not a molecular system file", path.display()))
    })
}

/// # Safety
/// `options` must be null or initialized according to the header.
unsafe fn conversion_options(
    options: &mol_convert_options,
    target: SystemFormat,
) -> MolResult<ConversionOptions> {
    // SAFETY: the header requires an array of the stated length.
    let names = unsafe {
        array(
            options.allowed_losses,
            options.allowed_loss_count,
            "allowed_losses",
        )
    }?;
    let mut policy = ConversionPolicy::default();
    for name in names {
        // SAFETY: the header requires terminated strings.
        let name = unsafe { text_argument(*name, "allowed_losses") }?;
        policy = policy.allow_loss(name.parse::<LossKind>().map_err(argument)?);
    }
    let mut result = ConversionOptions {
        policy,
        constraints: match options.constraints {
            MOL_CONSTRAINTS_NONE => ConstraintMode::None,
            MOL_CONSTRAINTS_H_BONDS => ConstraintMode::HBonds,
            _ => return Err(argument("unknown constraints value")),
        },
        cutoff_nm: (options.cutoff_nm != 0.0).then_some(options.cutoff_nm),
        rf_dielectric: (options.reaction_field_dielectric != 0.0)
            .then_some(options.reaction_field_dielectric),
        coordinates_preserved_separately: !options.output_coordinates.is_null(),
        ..ConversionOptions::default()
    };
    match (options.method, target) {
        (MOL_METHOD_DEFAULT, _) => {}
        (MOL_METHOD_NO_CUTOFF, SystemFormat::OpenMmSystemXml) => {
            result.openmm_method = Some(OpenMmMethod::NoCutoff);
        }
        (MOL_METHOD_REACTION_FIELD, SystemFormat::OpenMmSystemXml) => {
            result.openmm_method = Some(OpenMmMethod::ReactionField);
        }
        (MOL_METHOD_PME, SystemFormat::OpenMmSystemXml) => {
            result.openmm_method = Some(OpenMmMethod::Pme);
        }
        (MOL_METHOD_CUTOFF, SystemFormat::GromacsTopology) => {
            result.gromacs_method = Some(GromacsMethod::Cutoff);
        }
        (MOL_METHOD_REACTION_FIELD, SystemFormat::GromacsTopology) => {
            result.gromacs_method = Some(GromacsMethod::ReactionField);
        }
        (MOL_METHOD_PME, SystemFormat::GromacsTopology) => {
            result.gromacs_method = Some(GromacsMethod::Pme);
        }
        _ => return Err(argument("the output format has no such method")),
    }
    Ok(result)
}

fn blocked(prepared: &PreparedConversion) -> MolError {
    let mut losses = prepared
        .plan
        .losses
        .iter()
        .filter(|loss| !loss.approved)
        .map(|loss| loss.kind.as_str())
        .collect::<Vec<_>>();
    losses.sort_unstable();
    losses.dedup();
    let mut message = "conversion blocked".to_owned();
    if !losses.is_empty() {
        message.push_str(&format!("; allowed_losses lacks {}", losses.join(",")));
    }
    for issue in &prepared.plan.blockers {
        message.push_str(&format!("; {}", issue.message));
    }
    MolError::unsupported(message)
}

impl mol_conversion {
    fn new(prepared: PreparedConversion, written: Vec<String>) -> MolResult<Self> {
        let warnings = prepared
            .warnings
            .iter()
            .chain(&written)
            .chain(&prepared.loaded.warnings)
            .chain(prepared.plan.warnings.iter().map(|issue| &issue.message))
            .collect::<Vec<_>>();
        let report = serde_json::json!({
            "plan": prepared.plan,
            "warnings": warnings,
            "atom_order": prepared.atom_order,
        });
        Ok(Self {
            report: c_string(&report.to_string()),
            warnings: warnings.iter().map(|text| c_string(text)).collect(),
            atom_order: prepared.atom_order.unwrap_or_default(),
        })
    }
}

#[no_mangle]
pub unsafe extern "C" fn mol_convert_system(
    input: *const c_char,
    output: *const c_char,
    options: *const mol_convert_options,
    out: *mut *mut mol_conversion,
) -> i32 {
    guard(|| {
        // The result is optional; without it only the files are written.
        if !out.is_null() {
            // SAFETY: non-null and writable according to the header.
            unsafe { clear(out) }?;
        }
        // SAFETY: the header requires terminated strings.
        let (input, output) = unsafe { (path_argument(input)?, path_argument(output)?) };
        let target = system_format(&output)?;
        // SAFETY: the header requires null or initialized options.
        let options = unsafe {
            sized_options(
                options,
                offset_of!(mol_convert_options, output_table_prefix),
                "mol_convert_options",
            )
        }?;
        // SAFETY: the header requires null or initialized input options.
        let (coordinates, load) =
            unsafe { load_options(options.as_ref().map_or(std::ptr::null(), |o| o.input)) }?;
        let mut paths = [None, None, None];
        let mut table_prefix = None;
        let mut conversion = ConversionOptions::default();
        if let Some(options) = &options {
            // SAFETY: the header requires null or terminated strings, and an
            // array of the stated length.
            unsafe {
                conversion = conversion_options(options, target)?;
                table_prefix = optional_path(options.output_table_prefix)?;
                paths = [
                    optional_path(options.output_coordinates)?,
                    optional_path(options.output_mdp)?,
                    optional_path(options.output_restraint_coordinates)?,
                ];
            }
        }
        let mut outputs = Outputs::default();
        let system = outputs.add(output)?;
        let mut temporary = [None, None, None];
        for (slot, path) in temporary.iter_mut().zip(paths) {
            *slot = path.map(|path| outputs.add(path)).transpose()?;
        }
        let loaded = load_system(&input, coordinates.as_deref(), &load)?;
        let prepared = prepare_conversion(loaded, target, &conversion)?;
        if !prepared.plan.execution_ready {
            return Err(blocked(&prepared));
        }
        let tables = table_prefix
            .map_or_else(Vec::new, |prefix| {
                dihedral_table_paths(&prefix, &prepared.loaded.hamiltonian)
            })
            .into_iter()
            .map(|path| outputs.add(path))
            .collect::<MolResult<Vec<_>>>()?;
        let [coordinates, mdp, restraint_coordinates] = &temporary;
        let summary = write_prepared_files(
            &prepared,
            &SystemOutputPaths {
                system: &system,
                coordinates: coordinates.as_deref(),
                mdp: mdp.as_deref(),
                restraint_coordinates: restraint_coordinates.as_deref(),
                dihedral_tables: &tables,
            },
        )?;
        let result = mol_conversion::new(prepared, summary.warnings)?;
        outputs.commit()?;
        if !out.is_null() {
            // SAFETY: `out` was checked above.
            unsafe { store(out, result) };
        }
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_conversion_free(conversion: *mut mol_conversion) {
    // SAFETY: the header requires a live handle that is not used again.
    unsafe { release(conversion) };
}

#[no_mangle]
pub unsafe extern "C" fn mol_conversion_report_json(
    conversion: *const mol_conversion,
) -> *const c_char {
    // SAFETY: the header requires null or a live handle.
    unsafe { conversion.as_ref() }.map_or(std::ptr::null(), |result| result.report.as_ptr())
}

#[no_mangle]
pub unsafe extern "C" fn mol_conversion_warning(
    conversion: *const mol_conversion,
    index: usize,
) -> *const c_char {
    // SAFETY: the header requires null or a live handle.
    unsafe { conversion.as_ref() }
        .and_then(|result| result.warnings.get(index))
        .map_or(std::ptr::null(), |text| text.as_ptr())
}

#[no_mangle]
pub unsafe extern "C" fn mol_conversion_atom_order(
    conversion: *const mol_conversion,
    count: *mut usize,
) -> *const usize {
    // SAFETY: the header requires null or a live handle.
    let order = unsafe { conversion.as_ref() }.map_or(&[][..], |result| &result.atom_order);
    if !count.is_null() {
        // SAFETY: non-null and writable according to the header.
        unsafe { count.write(order.len()) };
    }
    first(order)
}
