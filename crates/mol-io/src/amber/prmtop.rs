use std::collections::{HashMap, HashSet};
use std::fs;
use std::path::Path;

use mol_core::{
    Angle, AtomId, BondOrder, Cell, Diagnostic, DiagnosticCode, Length, Mass, MolError, MolResult,
    NewAtom, Structure, StructureBuilder,
};
use mol_model::{
    BoundaryCondition, CombinationRule, DihedralKind, ForceSwitch, Hamiltonian, LjParameters,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialSwitch, PotentialTerm,
    SimulationSettings, Topology, TopologyBuilder,
};

use super::AmberReadOptions;

const AMBER_CHARGE_SCALE: f64 = 18.222_3;
/// AMBER stores `K` for `K (x - x0)^2`; the IR stores `k` for `k / 2 (x - x0)^2`.
pub(super) const AMBER_HARMONIC_FACTOR: f64 = 2.0;
const KCAL_TO_KJ: f64 = 4.184;
const ANGSTROM_TO_NM: f64 = 0.1;
const BOND_FORCE_TO_KJ_NM2: f64 = KCAL_TO_KJ / (ANGSTROM_TO_NM * ANGSTROM_TO_NM);

#[derive(Debug, Clone, PartialEq)]
pub struct AmberTopologyData {
    pub structure: Structure,
    pub topology: Topology,
    pub hamiltonian: Hamiltonian,
    pub cell: Option<Cell>,
    /// Atomic charges in elementary-charge units.
    pub charges_e: Vec<f64>,
    pub atom_types: Vec<String>,
    pub nonbonded_type_indexes: Vec<usize>,
    pub warnings: Vec<String>,
    pub source_files: Vec<String>,
}

#[derive(Debug, Clone)]
struct FlagSection {
    format: FormatSpec,
    lines: Vec<String>,
    line: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum FormatKind {
    Integer,
    Float,
    String,
}

#[derive(Debug, Clone, Copy)]
struct FormatSpec {
    count: usize,
    width: usize,
    kind: FormatKind,
}

pub(crate) fn read_path(path: &Path, options: AmberReadOptions) -> MolResult<AmberTopologyData> {
    let metadata = fs::metadata(path).map_err(|error| {
        MolError::invalid(format!(
            "cannot stat AMBER prmtop {}: {error}",
            path.display()
        ))
    })?;
    if metadata.len() > options.max_input_bytes as u64 {
        return Err(MolError::invalid(format!(
            "AMBER prmtop {} exceeds the size limit",
            path.display()
        )));
    }
    let text = fs::read_to_string(path).map_err(|error| {
        MolError::invalid(format!(
            "cannot read AMBER prmtop {}: {error}",
            path.display()
        ))
    })?;
    let flags = parse_flags(path, &text)?;
    materialize(path, flags, options)
}

fn parse_flags(path: &Path, text: &str) -> MolResult<HashMap<String, FlagSection>> {
    let mut flags = HashMap::new();
    let mut current = None;
    let mut version_seen = false;
    for (index, physical) in text.lines().enumerate() {
        let line_number = index + 1;
        let line = physical.trim_end_matches('\r');
        if line.starts_with("%VERSION") {
            version_seen = true;
            continue;
        }
        if let Some(name) = line.strip_prefix("%FLAG") {
            let name = name.trim().to_owned();
            if name.is_empty() {
                return Err(error(path, line_number, "empty AMBER FLAG name"));
            }
            if flags.contains_key(&name) {
                return Err(error(
                    path,
                    line_number,
                    format!("duplicate AMBER FLAG {name}"),
                ));
            }
            current = Some(name.clone());
            flags.insert(
                name,
                FlagSection {
                    format: FormatSpec {
                        count: 0,
                        width: 0,
                        kind: FormatKind::String,
                    },
                    lines: Vec::new(),
                    line: line_number,
                },
            );
            continue;
        }
        if line.starts_with("%COMMENT") {
            continue;
        }
        if let Some(format) = line.strip_prefix("%FORMAT") {
            let name = current
                .as_ref()
                .ok_or_else(|| error(path, line_number, "AMBER FORMAT appears before FLAG"))?;
            let section = flags
                .get_mut(name)
                .ok_or_else(|| MolError::invalid("internal AMBER flag index is invalid"))?;
            section.format = parse_format(path, line_number, format)?;
            continue;
        }
        if line.starts_with('%') {
            return Err(error(path, line_number, "unsupported AMBER directive"));
        }
        let name = current
            .as_ref()
            .ok_or_else(|| error(path, line_number, "AMBER data appears before FLAG"))?;
        let section = flags
            .get_mut(name)
            .ok_or_else(|| MolError::invalid("internal AMBER flag index is invalid"))?;
        if section.format.count == 0 {
            return Err(error(path, line_number, "AMBER FLAG has no FORMAT"));
        }
        section.lines.push(line.to_owned());
    }
    if !version_seen {
        return Err(MolError::invalid(
            "old-style AMBER topologies are outside the declared subset",
        ));
    }
    Ok(flags)
}

fn parse_format(path: &Path, line: usize, text: &str) -> MolResult<FormatSpec> {
    let text = text.trim();
    let inner = text
        .strip_prefix('(')
        .and_then(|value| value.strip_suffix(')'))
        .ok_or_else(|| error(path, line, "invalid AMBER FORMAT"))?;
    let mut chars = inner.chars().peekable();
    let mut count_text = String::new();
    while chars.peek().is_some_and(|value| value.is_ascii_digit()) {
        if let Some(value) = chars.next() {
            count_text.push(value);
        }
    }
    let kind = match chars.next() {
        Some('I' | 'i') => FormatKind::Integer,
        Some('E' | 'e' | 'F' | 'f' | 'D' | 'd') => FormatKind::Float,
        Some('A' | 'a') => FormatKind::String,
        _ => return Err(error(path, line, "unsupported AMBER FORMAT type")),
    };
    let mut width_text = String::new();
    while chars.peek().is_some_and(|value| value.is_ascii_digit()) {
        if let Some(value) = chars.next() {
            width_text.push(value);
        }
    }
    if chars.peek() == Some(&'.') {
        chars.next();
        if !matches!(kind, FormatKind::Float) {
            return Err(error(
                path,
                line,
                "AMBER FORMAT precision requires a floating type",
            ));
        }
        let mut precision = String::new();
        while chars.peek().is_some_and(|value| value.is_ascii_digit()) {
            if let Some(value) = chars.next() {
                precision.push(value);
            }
        }
        if precision.is_empty() {
            return Err(error(path, line, "AMBER FORMAT precision is empty"));
        }
    }
    if chars.next().is_some() {
        return Err(error(path, line, "unsupported AMBER FORMAT suffix"));
    }
    let count = if count_text.is_empty() {
        1
    } else {
        count_text
            .parse::<usize>()
            .map_err(|_| error(path, line, "invalid AMBER FORMAT repeat count"))?
    };
    let width = width_text
        .parse::<usize>()
        .map_err(|_| error(path, line, "invalid AMBER FORMAT width"))?;
    if count == 0 || width == 0 {
        return Err(error(
            path,
            line,
            "AMBER FORMAT dimensions must be positive",
        ));
    }
    Ok(FormatSpec { count, width, kind })
}

fn materialize(
    path: &Path,
    flags: HashMap<String, FlagSection>,
    options: AmberReadOptions,
) -> MolResult<AmberTopologyData> {
    for unsupported in [
        "CTITLE",
        "CMAP_COUNT",
        "CMAP_RESOLUTION",
        "CMAP_INDEX",
        "LENNARD_JONES_CCOEF",
        "LENNARD_JONES_14_ACOEF",
        "LENNARD_JONES_14_BCOEF",
        "LENNARD_JONES_14_CCOEF",
    ] {
        if flags.contains_key(unsupported) {
            return Err(MolError::unsupported(format!(
                "AMBER FLAG {unsupported} is outside the declared subset"
            )));
        }
    }
    if flags.keys().any(|name| name.starts_with("CMAP_PARAMETER_")) {
        return Err(MolError::unsupported(
            "AMBER CMAP parameters are outside the declared subset",
        ));
    }

    let pointers = parse_ints_range(path, section(&flags, "POINTERS")?, 31, 32)?;
    let natom = pointer(&pointers, 0, "NATOM")?;
    let ntypes = pointer(&pointers, 1, "NTYPES")?;
    let nbonh = pointer(&pointers, 2, "NBONH")?;
    let mbona = pointer(&pointers, 3, "MBONA")?;
    let ntheth = pointer(&pointers, 4, "NTHETH")?;
    let mtheta = pointer(&pointers, 5, "MTHETA")?;
    let nphih = pointer(&pointers, 6, "NPHIH")?;
    let mphia = pointer(&pointers, 7, "MPHIA")?;
    let next = pointer(&pointers, 10, "NEXT")?;
    let nres = pointer(&pointers, 11, "NRES")?;
    let nbona = pointer(&pointers, 12, "NBONA")?;
    let ntheta = pointer(&pointers, 13, "NTHETA")?;
    let nphia = pointer(&pointers, 14, "NPHIA")?;
    let numbnd = pointer(&pointers, 15, "NUMBND")?;
    let numang = pointer(&pointers, 16, "NUMANG")?;
    let nptra = pointer(&pointers, 17, "NPTRA")?;
    let nphb = pointer(&pointers, 19, "NPHB")?;
    let ifpert = pointer(&pointers, 20, "IFPERT")?;
    let ifbox = pointer(&pointers, 27, "IFBOX")?;
    let numextra = pointer(&pointers, 30, "NUMEXTRA")?;
    let ncopy = pointers.get(31).copied().unwrap_or(1);
    if natom == 0 || ntypes == 0 || nres == 0 {
        return Err(MolError::invalid(
            "AMBER atom, type, and residue counts must be positive",
        ));
    }
    if natom > options.max_atoms {
        return Err(MolError::invalid(format!(
            "AMBER atom count {natom} exceeds the configured cap {}",
            options.max_atoms
        )));
    }
    if natom > u32::MAX as usize {
        return Err(MolError::invalid(
            "AMBER atom count exceeds the AtomId range",
        ));
    }
    if ifpert != 0 || numextra != 0 || ncopy != 1 || nphb != 0 {
        return Err(MolError::unsupported(
            "AMBER perturbation, extra points, multiple copies, and 10-12 pairs are outside the declared subset",
        ));
    }
    if nbona != mbona || ntheta != mtheta || nphia != mphia {
        return Err(MolError::unsupported(
            "AMBER constraint bonds, angles, and dihedrals are outside the declared subset",
        ));
    }

    let atom_names = parse_strings(path, section(&flags, "ATOM_NAME")?, natom)?;
    let charges = parse_floats(path, section(&flags, "CHARGE")?, natom)?;
    let masses = parse_floats(path, section(&flags, "MASS")?, natom)?;
    let atom_type_indexes = parse_ints(path, section(&flags, "ATOM_TYPE_INDEX")?, natom)?;
    let atom_types = parse_strings(path, section(&flags, "AMBER_ATOM_TYPE")?, natom)?;
    let residue_labels = parse_strings(path, section(&flags, "RESIDUE_LABEL")?, nres)?;
    let residue_pointers = parse_ints(path, section(&flags, "RESIDUE_POINTER")?, nres)?;
    let atomic_numbers = flags
        .get("ATOMIC_NUMBER")
        .map(|section| parse_ints(path, section, natom))
        .transpose()?;
    let chain_ids = flags
        .get("RESIDUE_CHAINID")
        .map(|section| parse_strings(path, section, nres))
        .transpose()?;
    let residue_numbers = flags
        .get("RESIDUE_NUMBER")
        .map(|section| parse_ints(path, section, nres))
        .transpose()?;

    let bond_constants = parse_floats(path, section(&flags, "BOND_FORCE_CONSTANT")?, numbnd)?;
    let bond_lengths = parse_floats(path, section(&flags, "BOND_EQUIL_VALUE")?, numbnd)?;
    let angle_constants = parse_floats(path, section(&flags, "ANGLE_FORCE_CONSTANT")?, numang)?;
    let angle_equilibria = parse_floats(path, section(&flags, "ANGLE_EQUIL_VALUE")?, numang)?;
    let dihedral_constants =
        parse_floats(path, section(&flags, "DIHEDRAL_FORCE_CONSTANT")?, nptra)?;
    let dihedral_periodicities =
        parse_integral(path, section(&flags, "DIHEDRAL_PERIODICITY")?, nptra)?;
    let dihedral_phases = parse_floats(path, section(&flags, "DIHEDRAL_PHASE")?, nptra)?;
    let scee = flags
        .get("SCEE_SCALE_FACTOR")
        .map(|section| parse_floats(path, section, nptra))
        .transpose()?
        .unwrap_or_else(|| vec![1.2; nptra]);
    let scnb = flags
        .get("SCNB_SCALE_FACTOR")
        .map(|section| parse_floats(path, section, nptra))
        .transpose()?
        .unwrap_or_else(|| vec![2.0; nptra]);

    let bonds_h = parse_ints(path, section(&flags, "BONDS_INC_HYDROGEN")?, nbonh * 3)?;
    let bonds_a = parse_ints(path, section(&flags, "BONDS_WITHOUT_HYDROGEN")?, mbona * 3)?;
    let angles_h = parse_ints(path, section(&flags, "ANGLES_INC_HYDROGEN")?, ntheth * 4)?;
    let angles_a = parse_ints(
        path,
        section(&flags, "ANGLES_WITHOUT_HYDROGEN")?,
        mtheta * 4,
    )?;
    let dihedrals_h = parse_ints(path, section(&flags, "DIHEDRALS_INC_HYDROGEN")?, nphih * 5)?;
    let dihedrals_a = parse_ints(
        path,
        section(&flags, "DIHEDRALS_WITHOUT_HYDROGEN")?,
        mphia * 5,
    )?;
    let excluded_counts = parse_ints(path, section(&flags, "NUMBER_EXCLUDED_ATOMS")?, natom)?;
    let excluded_list = parse_ints(path, section(&flags, "EXCLUDED_ATOMS_LIST")?, next)?;
    let nonbonded_index = parse_ints(
        path,
        section(&flags, "NONBONDED_PARM_INDEX")?,
        ntypes * ntypes,
    )?;
    let lj_a = parse_floats(
        path,
        section(&flags, "LENNARD_JONES_ACOEF")?,
        ntypes * (ntypes + 1) / 2,
    )?;
    let lj_b = parse_floats(
        path,
        section(&flags, "LENNARD_JONES_BCOEF")?,
        ntypes * (ntypes + 1) / 2,
    )?;
    for (a, b) in lj_a.iter().zip(&lj_b) {
        if !(*a == 0.0 && *b == 0.0) && (*a <= 0.0 || *b <= 0.0) {
            return Err(MolError::invalid(
                "AMBER Lennard-Jones A/B coefficients must both be positive or both zero",
            ));
        }
    }

    let mut structure = StructureBuilder::new();
    let mut chains = HashMap::<String, mol_core::ChainId>::new();
    let mut residues = Vec::with_capacity(nres);
    for residue_index in 0..nres {
        let chain_name = chain_ids
            .as_ref()
            .map(|ids| ids[residue_index].trim())
            .filter(|name| !name.is_empty())
            .unwrap_or("SYSTEM");
        let chain = if let Some(chain) = chains.get(chain_name) {
            *chain
        } else {
            let chain = structure.add_chain(
                chain_name,
                Some(format!("amber-{}-{chain_name}", chains.len())),
            )?;
            chains.insert(chain_name.to_owned(), chain);
            chain
        };
        let source_number = residue_numbers
            .as_ref()
            .map(|numbers| numbers[residue_index])
            .unwrap_or((residue_index + 1) as i64);
        let source_number = i32::try_from(source_number)
            .map_err(|_| MolError::invalid("AMBER residue number is out of bounds"))?;
        let residue = structure.add_residue(
            residue_labels[residue_index].trim(),
            Some(source_number),
            Some(chain),
        )?;
        residues.push(residue);
    }
    let mut residue_starts = Vec::with_capacity(nres);
    for (index, value) in residue_pointers.iter().enumerate() {
        let start = usize::try_from(*value)
            .map_err(|_| MolError::invalid("AMBER residue pointer is too large"))?;
        if start == 0 || start > natom {
            return Err(MolError::invalid("AMBER residue pointer is out of bounds"));
        }
        if index > 0 && start <= residue_starts[index - 1] {
            return Err(MolError::invalid(
                "AMBER residue pointers must be strictly increasing",
            ));
        }
        residue_starts.push(start);
    }
    if residue_starts[0] != 1 {
        return Err(MolError::invalid("AMBER first residue pointer must be one"));
    }
    let mut atom_residues = vec![None; natom];
    for (index, start) in residue_starts.iter().enumerate() {
        let end = residue_starts.get(index + 1).copied().unwrap_or(natom + 1);
        for atom_residue in atom_residues.iter_mut().take(end - 1).skip(start - 1) {
            *atom_residue = Some(residues[index]);
        }
    }
    let mut nonbonded_type_indexes = Vec::with_capacity(natom);
    for atom_index in 0..natom {
        if atom_names[atom_index].trim().is_empty() {
            return Err(MolError::invalid("AMBER atom names must not be empty"));
        }
        if masses[atom_index] <= 0.0 {
            return Err(MolError::invalid("AMBER atom masses must be positive"));
        }
        let type_index = usize::try_from(atom_type_indexes[atom_index])
            .map_err(|_| MolError::invalid("AMBER atom type index is too large"))?;
        if type_index == 0 || type_index > ntypes {
            return Err(MolError::invalid("AMBER atom type index is out of bounds"));
        }
        nonbonded_type_indexes.push(type_index - 1);
        let residue = atom_residues[atom_index]
            .ok_or_else(|| MolError::invalid("AMBER atom is not assigned to a residue"))?;
        let chain = structure.residues[residue.index()].chain;
        let mut atom = NewAtom::new(atom_names[atom_index].trim())
            .with_residue(residue, chain)
            .with_source_number((atom_index + 1) as u32)
            .with_mass(Mass::new(masses[atom_index]));
        if let Some(numbers) = &atomic_numbers {
            if let Some(element) = element_from_atomic_number(numbers[atom_index]) {
                atom = atom.with_element(element);
            }
        }
        structure.add_atom(atom)?;
    }

    let mut topology = TopologyBuilder::new();
    let mut terms = Vec::new();
    for (atoms, source) in [
        (bonds_h, "BONDS_INC_HYDROGEN"),
        (bonds_a, "BONDS_WITHOUT_HYDROGEN"),
    ] {
        for chunk in atoms.as_chunks::<3>().0 {
            let first = decode_atom(chunk[0], natom)?;
            let second = decode_atom(chunk[1], natom)?;
            let type_index = parameter_index(chunk[2], numbnd)?;
            let first = atom_id(first)?;
            let second = atom_id(second)?;
            structure.add_bond(first, second, BondOrder::Single)?;
            topology.add_bond(first, second)?;
            push_term(
                &mut terms,
                PotentialTerm::BondHarmonic {
                    atoms: [first, second],
                    force_constant_kj_per_mol_nm2: bond_constants[type_index]
                        * BOND_FORCE_TO_KJ_NM2
                        * AMBER_HARMONIC_FACTOR,
                    equilibrium: Length::new(bond_lengths[type_index] * ANGSTROM_TO_NM),
                    source: format!("AMBER {source} type {}", type_index + 1),
                },
                &options,
            )?;
        }
    }
    for (atoms, source) in [
        (angles_h, "ANGLES_INC_HYDROGEN"),
        (angles_a, "ANGLES_WITHOUT_HYDROGEN"),
    ] {
        for chunk in atoms.as_chunks::<4>().0 {
            let atoms = [
                atom_id(decode_atom(chunk[0], natom)?)?,
                atom_id(decode_atom(chunk[1], natom)?)?,
                atom_id(decode_atom(chunk[2], natom)?)?,
            ];
            let type_index = parameter_index(chunk[3], numang)?;
            topology.add_angle(atoms)?;
            push_term(
                &mut terms,
                PotentialTerm::AngleHarmonic {
                    atoms,
                    force_constant_kj_per_mol_rad2: angle_constants[type_index]
                        * KCAL_TO_KJ
                        * AMBER_HARMONIC_FACTOR,
                    equilibrium: Angle::new(angle_equilibria[type_index]),
                    source: format!("AMBER {source} type {}", type_index + 1),
                },
                &options,
            )?;
        }
    }

    let mut dihedral_geometry = HashSet::new();
    let mut exception_scales = HashMap::<(usize, usize), (f64, f64)>::new();
    for (atoms, source) in [
        (dihedrals_h, "DIHEDRALS_INC_HYDROGEN"),
        (dihedrals_a, "DIHEDRALS_WITHOUT_HYDROGEN"),
    ] {
        for chunk in atoms.as_chunks::<5>().0 {
            let improper = chunk[3] < 0;
            let ignore_end = chunk[2] < 0 || improper;
            let atom_indexes = [
                decode_atom(chunk[0], natom)?,
                decode_atom(chunk[1], natom)?,
                decode_atom(
                    i64::try_from(chunk[2].unsigned_abs())
                        .map_err(|_| MolError::invalid("AMBER atom index is too large"))?,
                    natom,
                )?,
                decode_atom(
                    i64::try_from(chunk[3].unsigned_abs())
                        .map_err(|_| MolError::invalid("AMBER atom index is too large"))?,
                    natom,
                )?,
            ];
            let type_index = parameter_index(chunk[4], nptra)?;
            let kind = if improper {
                DihedralKind::Improper
            } else {
                DihedralKind::Proper
            };
            let atoms = [
                atom_id(atom_indexes[0])?,
                atom_id(atom_indexes[1])?,
                atom_id(atom_indexes[2])?,
                atom_id(atom_indexes[3])?,
            ];
            let reversed = [atoms[3], atoms[2], atoms[1], atoms[0]];
            let canonical = match kind {
                DihedralKind::Proper => atoms.min(reversed),
                DihedralKind::Improper => atoms,
            };
            if dihedral_geometry.insert((canonical, kind)) {
                topology.add_dihedral(atoms, kind)?;
            }
            let periodicity = dihedral_periodicities[type_index];
            if periodicity < 0 {
                return Err(MolError::invalid(
                    "AMBER dihedral periodicity must be nonnegative",
                ));
            }
            if periodicity > 0 {
                let periodicity = u32::try_from(periodicity)
                    .map_err(|_| MolError::invalid("AMBER dihedral periodicity is too large"))?;
                push_term(
                    &mut terms,
                    PotentialTerm::DihedralPeriodic {
                        atoms,
                        kind,
                        force_constant_kj_per_mol: dihedral_constants[type_index] * KCAL_TO_KJ,
                        periodicity,
                        phase: Angle::new(dihedral_phases[type_index]),
                        source: format!("AMBER {source} type {}", type_index + 1),
                    },
                    &options,
                )?;
            }
            if !ignore_end {
                if !scee[type_index].is_finite()
                    || !scnb[type_index].is_finite()
                    || scee[type_index] <= 0.0
                    || scnb[type_index] <= 0.0
                {
                    return Err(MolError::invalid(
                        "AMBER SCEE/SCNB must be positive and finite",
                    ));
                }
                let key = pair_key(atom_indexes[0], atom_indexes[3]);
                let scales = (1.0 / scee[type_index], 1.0 / scnb[type_index]);
                if let Some(previous) = exception_scales.insert(key, scales) {
                    if (previous.0 - scales.0).abs() > 1.0e-12
                        || (previous.1 - scales.1).abs() > 1.0e-12
                    {
                        return Err(MolError::invalid(
                            "AMBER dihedrals give conflicting 1-4 scale factors",
                        ));
                    }
                }
            }
        }
    }

    let mut exclusions = HashSet::new();
    let mut adjacency = vec![Vec::new(); natom];
    for bond in &structure.bonds {
        let key = pair_key(bond.first.index(), bond.second.index());
        exclusions.insert(key);
        adjacency[bond.first.index()].push(bond.second.index());
        adjacency[bond.second.index()].push(bond.first.index());
    }
    for neighbors in &adjacency {
        for first in neighbors {
            for second in neighbors {
                if first != second {
                    exclusions.insert(pair_key(*first, *second));
                }
            }
        }
    }
    let mut excluded_offset = 0;
    for (atom_index, count) in excluded_counts.iter().enumerate() {
        let count = usize::try_from(*count)
            .map_err(|_| MolError::invalid("AMBER exclusion count is too large"))?;
        if excluded_offset + count > excluded_list.len() {
            return Err(MolError::invalid("AMBER exclusion list is truncated"));
        }
        for value in &excluded_list[excluded_offset..excluded_offset + count] {
            if *value == 0 {
                continue;
            }
            let other = decode_excluded_atom(*value, natom)?;
            let key = pair_key(atom_index, other);
            // AMBER also lists 1-4 pairs here and restores them, scaled, through
            // the active dihedrals.
            if !exception_scales.contains_key(&key) {
                exclusions.insert(key);
            }
        }
        excluded_offset += count;
    }
    if excluded_offset != excluded_list.len() {
        return Err(MolError::invalid("AMBER exclusion list has unused entries"));
    }

    let mut sorted_exclusions = exclusions.iter().copied().collect::<Vec<_>>();
    sorted_exclusions.sort_unstable();
    for (first, second) in sorted_exclusions {
        topology.add_exclusion(atom_id(first)?, atom_id(second)?)?;
    }

    let mut warnings = Vec::new();
    let cell = parse_box(path, &flags, ifbox, &mut warnings)?;
    let charges = charges
        .into_iter()
        .map(|charge| charge / AMBER_CHARGE_SCALE)
        .collect::<Vec<_>>();
    let mut nonbonded_pair_count = 0;
    let mut exception_keys = exception_scales.keys().copied().collect::<Vec<_>>();
    exception_keys.sort_unstable();
    for (first, second) in exception_keys {
        if exclusions.contains(&(first, second)) {
            continue;
        }
        let (charge_scale, lj_scale) = exception_scales[&(first, second)];
        let first_type = nonbonded_type_indexes[first];
        let second_type = nonbonded_type_indexes[second];
        let parameter = nonbonded_parameter(
            first_type,
            second_type,
            ntypes,
            &nonbonded_index,
            &lj_a,
            &lj_b,
        )?;
        let first = atom_id(first)?;
        let second = atom_id(second)?;
        let (lj_sigma, lj_epsilon) = match parameter {
            Some((sigma, epsilon)) => (Some(Length::new(sigma)), Some(epsilon * lj_scale)),
            None => (None, None),
        };
        topology.add_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            Some(charges[first.index()] * charges[second.index()] * charge_scale),
            lj_sigma,
            lj_epsilon,
        )?;
        nonbonded_pair_count += 1;
        check_pair_cap(nonbonded_pair_count, &options)?;
        if let Some((sigma, epsilon)) = parameter {
            if epsilon * lj_scale != 0.0 {
                push_term(
                    &mut terms,
                    PotentialTerm::NonbondedLj126 {
                        atoms: [first, second],
                        sigma: Length::new(sigma),
                        epsilon_kj_per_mol: epsilon * lj_scale,
                        source: "AMBER 1-4 Lennard-Jones".to_owned(),
                    },
                    &options,
                )?;
            }
        }
        let charge_product = charges[first.index()] * charges[second.index()] * charge_scale;
        if charge_product != 0.0 {
            push_term(
                &mut terms,
                PotentialTerm::NonbondedCoulomb {
                    atoms: [first, second],
                    charge_product_e2: charge_product,
                    source: "AMBER 1-4 Coulomb".to_owned(),
                },
                &options,
            )?;
        }
    }
    check_pair_cap(nonbonded_pair_count + ntypes * (ntypes + 1) / 2, &options)?;
    let lj = PairwiseNonbonded::build_table(ntypes, |low, high| {
        let (sigma, epsilon) =
            nonbonded_parameter(low, high, ntypes, &nonbonded_index, &lj_a, &lj_b)?
                .unwrap_or((0.0, 0.0));
        Ok(LjParameters::new(Length::new(sigma), epsilon))
    })?;
    let pairwise = PairwiseNonbonded {
        charges_e: charges.clone(),
        type_indexes: nonbonded_type_indexes.clone(),
        type_count: ntypes,
        lj,
        excluded: PairwiseNonbonded::excluded_pairs(&topology),
        source: "AMBER CHARGE and LENNARD_JONES coefficients".to_owned(),
    };
    let charge_scales = exception_scales
        .values()
        .map(|scales| scales.0)
        .collect::<Vec<_>>();
    let lj_scales = exception_scales
        .values()
        .map(|scales| scales.1)
        .collect::<Vec<_>>();
    let uniform_charge_scale = charge_scales.first().is_some_and(|first| {
        charge_scales
            .iter()
            .all(|scale| (scale - first).abs() <= 1.0e-12)
    });
    let uniform_lj_scale = lj_scales.first().is_some_and(|first| {
        lj_scales
            .iter()
            .all(|scale| (scale - first).abs() <= 1.0e-12)
    });
    if !uniform_charge_scale || !uniform_lj_scale {
        warnings.push(
            "AMBER 1-4 scales vary by dihedral type; global scale metadata uses conventional defaults and explicit exception pairs are authoritative".to_owned(),
        );
    }
    let charge_scale_14 = if uniform_charge_scale {
        charge_scales.first().copied().unwrap_or(1.0 / 1.2)
    } else {
        1.0 / 1.2
    };
    let lj_scale_14 = if uniform_lj_scale {
        lj_scales.first().copied().unwrap_or(1.0 / 2.0)
    } else {
        1.0 / 2.0
    };
    let hamiltonian = Hamiltonian {
        terms,
        pairwise: Some(pairwise),
        nonbonded: NonbondedRules {
            combination_rule: CombinationRule::LorentzBerthelot,
            charge_scale_12: 0.0,
            charge_scale_13: 0.0,
            charge_scale_14,
            lj_scale_12: 0.0,
            lj_scale_13: 0.0,
            lj_scale_14,
        },
        settings: SimulationSettings {
            boundary: if cell.is_some() {
                BoundaryCondition::Periodic
            } else {
                BoundaryCondition::NonPeriodic
            },
            long_range_electrostatics: LongRangeElectrostatics::Unknown,
            cutoff: None,
            force_switch: ForceSwitch::None,
            lj_potential_switch: PotentialSwitch::None,
            coulomb_potential_switch: PotentialSwitch::None,
            switch_distance: None,
            dielectric_constant: None,
            reaction_field_dielectric_constant: None,
        },
    };
    let structure = structure.build();
    let topology = topology.build();
    topology.validate(&structure)?;
    hamiltonian.validate(&structure)?;
    Ok(AmberTopologyData {
        structure,
        topology,
        hamiltonian,
        cell,
        charges_e: charges,
        atom_types,
        nonbonded_type_indexes,
        warnings,
        source_files: vec![path.display().to_string()],
    })
}

fn section<'a>(flags: &'a HashMap<String, FlagSection>, name: &str) -> MolResult<&'a FlagSection> {
    flags
        .get(name)
        .ok_or_else(|| MolError::invalid(format!("missing required AMBER FLAG {name}")))
}

fn parse_ints(path: &Path, section: &FlagSection, expected: usize) -> MolResult<Vec<i64>> {
    parse_ints_range(path, section, expected, expected)
}

fn parse_ints_range(
    path: &Path,
    section: &FlagSection,
    minimum: usize,
    maximum: usize,
) -> MolResult<Vec<i64>> {
    let fields = parse_fields(path, section, minimum, maximum, FormatKind::Integer)?;
    fields
        .into_iter()
        .map(|value| {
            value
                .parse::<i64>()
                .map_err(|_| flag_error(path, section, format!("invalid integer value {value}")))
        })
        .collect()
}

/// Reads whole numbers that AMBER stores in a floating-point section.
fn parse_integral(path: &Path, section: &FlagSection, expected: usize) -> MolResult<Vec<i64>> {
    if section.format.kind == FormatKind::Integer {
        return parse_ints(path, section, expected);
    }
    parse_floats(path, section, expected)?
        .into_iter()
        .map(|value| {
            if value.fract() == 0.0 && value.abs() <= f64::from(u32::MAX) {
                Ok(value as i64)
            } else {
                Err(flag_error(
                    path,
                    section,
                    format!("expected a whole number, found {value}"),
                ))
            }
        })
        .collect()
}

fn parse_floats(path: &Path, section: &FlagSection, expected: usize) -> MolResult<Vec<f64>> {
    let fields = parse_fields(path, section, expected, expected, FormatKind::Float)?;
    fields
        .into_iter()
        .map(|value| {
            let parsed = value.parse::<f64>().map_err(|_| {
                flag_error(
                    path,
                    section,
                    format!("invalid floating-point value {value}"),
                )
            })?;
            if !parsed.is_finite() {
                return Err(flag_error(
                    path,
                    section,
                    format!("non-finite floating-point value {value}"),
                ));
            }
            Ok(parsed)
        })
        .collect()
}

fn parse_strings(path: &Path, section: &FlagSection, expected: usize) -> MolResult<Vec<String>> {
    parse_fields(path, section, expected, expected, FormatKind::String)
}

fn parse_fields(
    path: &Path,
    section: &FlagSection,
    minimum: usize,
    maximum: usize,
    expected_kind: FormatKind,
) -> MolResult<Vec<String>> {
    if !matches!(
        (section.format.kind, expected_kind),
        (FormatKind::Integer, FormatKind::Integer)
            | (FormatKind::Float, FormatKind::Float)
            | (FormatKind::String, FormatKind::String)
    ) {
        return Err(flag_error(path, section, "unexpected AMBER FLAG data type"));
    }
    let mut fields = Vec::new();
    for (line_index, line) in section.lines.iter().enumerate() {
        if !line.is_ascii() {
            return Err(flag_error(
                path,
                section,
                format!("non-ASCII data on line {}", section.line + line_index + 1),
            ));
        }
        let mut start = 0;
        while start < line.len() {
            let end = (start + section.format.width).min(line.len());
            let field = line[start..end].trim();
            if !field.is_empty() || expected_kind == FormatKind::String {
                fields.push(field.to_owned());
            }
            start = end;
        }
    }
    if expected_kind == FormatKind::String && fields.len() > maximum {
        let last_nonempty = fields.iter().rposition(|value| !value.is_empty());
        if last_nonempty.is_some_and(|index| index >= maximum) {
            return Err(flag_error(
                path,
                section,
                format!("too many AMBER string values; expected at most {maximum}"),
            ));
        }
        fields.truncate(maximum);
    }
    if fields.len() < minimum || fields.len() > maximum {
        return Err(flag_error(
            path,
            section,
            format!(
                "expected {minimum}..={maximum} values, found {}",
                fields.len()
            ),
        ));
    }
    Ok(fields)
}

fn pointer(pointers: &[i64], index: usize, name: &str) -> MolResult<usize> {
    let value = pointers
        .get(index)
        .copied()
        .ok_or_else(|| MolError::invalid(format!("AMBER POINTERS is missing {name}")))?;
    usize::try_from(value).map_err(|_| {
        MolError::invalid(format!(
            "AMBER POINTERS {name} must be nonnegative and fit in usize"
        ))
    })
}

fn decode_atom(value: i64, atom_count: usize) -> MolResult<usize> {
    // Packed indexes are zero-based coordinate offsets: 3 * (atom number - 1).
    if value < 0 || value % 3 != 0 {
        return Err(MolError::invalid(
            "AMBER packed atom index must be a nonnegative multiple of three",
        ));
    }
    let atom = usize::try_from(value / 3)
        .map_err(|_| MolError::invalid("AMBER packed atom index is too large"))?;
    if atom >= atom_count {
        return Err(MolError::invalid(
            "AMBER packed atom index is out of bounds",
        ));
    }
    Ok(atom)
}

fn decode_excluded_atom(value: i64, atom_count: usize) -> MolResult<usize> {
    if value <= 0 {
        return Err(MolError::invalid(
            "AMBER excluded atom indexes are positive and one-based",
        ));
    }
    let atom = usize::try_from(value)
        .map_err(|_| MolError::invalid("AMBER excluded atom index is too large"))?;
    if atom > atom_count {
        return Err(MolError::invalid(
            "AMBER excluded atom index is out of bounds",
        ));
    }
    Ok(atom - 1)
}

fn atom_id(index: usize) -> MolResult<AtomId> {
    AtomId::from_index(index)
        .ok_or_else(|| MolError::invalid("AMBER atom index exceeds the AtomId range"))
}

fn parameter_index(value: i64, count: usize) -> MolResult<usize> {
    if value <= 0 {
        return Err(MolError::invalid(
            "AMBER parameter type indexes are one-based",
        ));
    }
    let index = usize::try_from(value)
        .map_err(|_| MolError::invalid("AMBER parameter type index is too large"))?;
    if index > count {
        return Err(MolError::invalid(
            "AMBER parameter type index is out of bounds",
        ));
    }
    Ok(index - 1)
}

fn pair_key(first: usize, second: usize) -> (usize, usize) {
    if first <= second {
        (first, second)
    } else {
        (second, first)
    }
}

fn nonbonded_parameter(
    first_type: usize,
    second_type: usize,
    type_count: usize,
    indexes: &[i64],
    lj_a: &[f64],
    lj_b: &[f64],
) -> MolResult<Option<(f64, f64)>> {
    let matrix_index = first_type
        .checked_mul(type_count)
        .and_then(|value| value.checked_add(second_type))
        .ok_or_else(|| MolError::invalid("AMBER nonbonded matrix index overflow"))?;
    let parameter = indexes
        .get(matrix_index)
        .copied()
        .ok_or_else(|| MolError::invalid("AMBER nonbonded matrix index is out of bounds"))?;
    if parameter <= 0 {
        return Err(MolError::unsupported(
            "AMBER negative nonbonded parameter indexes (10-12 or special pairs) are unsupported",
        ));
    }
    let parameter = usize::try_from(parameter)
        .map_err(|_| MolError::invalid("AMBER nonbonded parameter index is too large"))?;
    if parameter > lj_a.len() || parameter > lj_b.len() {
        return Err(MolError::invalid(
            "AMBER nonbonded parameter index is out of bounds",
        ));
    }
    let a = lj_a[parameter - 1];
    let b = lj_b[parameter - 1];
    if a == 0.0 && b == 0.0 {
        return Ok(None);
    }
    if a <= 0.0 || b <= 0.0 {
        return Err(MolError::invalid(
            "AMBER Lennard-Jones A/B coefficients must both be positive or both zero",
        ));
    }
    let sigma = (a / b).powf(1.0 / 6.0) * ANGSTROM_TO_NM;
    let epsilon = b * b / (4.0 * a) * KCAL_TO_KJ;
    if !sigma.is_finite() || sigma <= 0.0 || !epsilon.is_finite() || epsilon < 0.0 {
        return Err(MolError::invalid(
            "converted AMBER Lennard-Jones parameters are invalid",
        ));
    }
    Ok(Some((sigma, epsilon)))
}

fn parse_box(
    path: &Path,
    flags: &HashMap<String, FlagSection>,
    ifbox: usize,
    warnings: &mut Vec<String>,
) -> MolResult<Option<Cell>> {
    match ifbox {
        0 => Ok(None),
        1 | 2 => {
            let values = parse_floats(path, section(flags, "BOX_DIMENSIONS")?, 4)?;
            let angle = values[0].to_radians();
            let lengths = [
                values[1] * ANGSTROM_TO_NM,
                values[2] * ANGSTROM_TO_NM,
                values[3] * ANGSTROM_TO_NM,
            ];
            if ifbox == 1 && (angle - std::f64::consts::FRAC_PI_2).abs() > 1.0e-6 {
                return Err(MolError::invalid(
                    "AMBER orthogonal BOX_DIMENSIONS must have a 90-degree angle",
                ));
            }
            super::cell_from_lengths_angles(lengths, [angle; 3]).map(Some)
        }
        3 => {
            warnings.push(
                "general triclinic AMBER prmtop box cannot be reconstructed from BOX_DIMENSIONS; use inpcrd box data".to_owned(),
            );
            Ok(None)
        }
        _ => Err(MolError::invalid("unsupported AMBER IFBOX value")),
    }
}

fn check_pair_cap(count: usize, options: &AmberReadOptions) -> MolResult<()> {
    if count > options.max_nonbonded_pairs {
        Err(MolError::invalid(format!(
            "AMBER nonbonded pair count exceeds {}",
            options.max_nonbonded_pairs
        )))
    } else {
        Ok(())
    }
}

fn push_term(
    terms: &mut Vec<PotentialTerm>,
    term: PotentialTerm,
    options: &AmberReadOptions,
) -> MolResult<()> {
    if terms.len() >= options.max_terms {
        return Err(MolError::invalid(format!(
            "AMBER potential term count exceeds {}",
            options.max_terms
        )));
    }
    terms.push(term);
    Ok(())
}

fn element_from_atomic_number(number: i64) -> Option<String> {
    let symbol = match number {
        1 => "H",
        6 => "C",
        7 => "N",
        8 => "O",
        9 => "F",
        11 => "Na",
        12 => "Mg",
        15 => "P",
        16 => "S",
        17 => "Cl",
        19 => "K",
        20 => "Ca",
        26 => "Fe",
        30 => "Zn",
        35 => "Br",
        53 => "I",
        _ => return None,
    };
    Some(symbol.to_owned())
}

fn flag_error(path: &Path, section: &FlagSection, message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_path(path.display().to_string())
            .with_text_position(section.line, 1)
            .with_field("amber.prmtop"),
    )
}

fn error(path: &Path, line: usize, message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_path(path.display().to_string())
            .with_text_position(line, 1)
            .with_field("amber.prmtop"),
    )
}
