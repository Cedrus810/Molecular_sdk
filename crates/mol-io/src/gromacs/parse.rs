use std::collections::{HashMap, HashSet};

use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};

use super::bonded::BondedTypes;
use super::preprocess::SourceLine;

#[derive(Debug, Clone)]
pub(crate) struct RawDefaults {
    pub nonbonded_function: u32,
    pub combination_rule: u32,
    pub gen_pairs: bool,
    pub fudge_lj: f64,
    pub fudge_qq: f64,
    pub source: String,
}

#[derive(Debug, Clone)]
pub(crate) struct RawAtomType {
    pub name: String,
    /// False for virtual-site and shell particle types.
    pub is_atom: bool,
    pub bonded_type: Option<String>,
    pub atomic_number: Option<u16>,
    pub mass: f64,
    pub charge: f64,
    pub v: f64,
    pub w: f64,
    pub source: String,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct RawLj {
    pub v: f64,
    pub w: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct RawAtom {
    pub atom_type: String,
    pub residue_number: i32,
    pub residue_name: String,
    pub name: String,
    pub charge: f64,
    pub mass: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct RawBond {
    pub first: usize,
    pub second: usize,
    pub equilibrium: f64,
    pub force_constant: f64,
    pub source: String,
}

#[derive(Debug, Clone)]
pub(crate) struct RawAngle {
    pub atoms: [usize; 3],
    pub equilibrium_degrees: f64,
    pub force_constant: f64,
    pub source: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RawDihedralKind {
    Proper,
    Improper,
}

#[derive(Debug, Clone)]
pub(crate) struct RawDihedral {
    pub atoms: [usize; 4],
    pub kind: RawDihedralKind,
    pub phase_degrees: f64,
    pub force_constant: f64,
    pub multiplicity: u32,
    pub source: String,
}

#[derive(Debug, Clone)]
pub(crate) struct RawConstraint {
    pub first: usize,
    pub second: usize,
    pub distance: f64,
    /// Whether the constraint also counts as a chemical bond.
    pub is_bond: bool,
}

#[derive(Debug, Clone)]
pub(crate) struct RawPair {
    pub first: usize,
    pub second: usize,
    pub explicit_lj: Option<RawLj>,
    pub charge_scale: Option<f64>,
    pub first_charge: Option<f64>,
    pub second_charge: Option<f64>,
    pub source: String,
}

#[derive(Debug, Clone)]
pub(crate) struct RawMolecule {
    pub name: String,
    pub nrexcl: usize,
    pub atoms: Vec<RawAtom>,
    pub bonds: Vec<RawBond>,
    pub angles: Vec<RawAngle>,
    pub dihedrals: Vec<RawDihedral>,
    pub constraints: Vec<RawConstraint>,
    pub exclusions: Vec<(usize, usize)>,
    pub pairs: Vec<RawPair>,
}

#[derive(Debug, Clone)]
pub(crate) struct RawTopology {
    pub defaults: Option<RawDefaults>,
    pub atom_types: Vec<RawAtomType>,
    pub pair_types: HashMap<(String, String), RawLj>,
    pub nonbond_params: HashMap<(String, String), RawLj>,
    pub molecules: Vec<RawMolecule>,
    pub system_name: Option<String>,
    pub molecule_counts: Vec<(String, usize)>,
    pub source_files: Vec<String>,
}

pub(crate) fn parse(lines: &[SourceLine]) -> MolResult<RawTopology> {
    let mut topology = RawTopology {
        defaults: None,
        atom_types: Vec::new(),
        pair_types: HashMap::new(),
        nonbond_params: HashMap::new(),
        molecules: Vec::new(),
        system_name: None,
        molecule_counts: Vec::new(),
        source_files: Vec::new(),
    };
    let mut section = String::new();
    let mut current_molecule = None;
    let mut atom_type_indexes = HashMap::<String, usize>::new();
    let mut bonded_types = BondedTypes::default();
    let mut molecule_names = HashSet::new();
    let mut system_seen = false;
    let mut molecules_seen = false;

    for line in lines {
        if !topology
            .source_files
            .contains(&line.path.display().to_string())
        {
            topology.source_files.push(line.path.display().to_string());
        }
        let trimmed = line.text.trim();
        if trimmed.starts_with('[') {
            if !trimmed.ends_with(']') {
                return Err(error(line, "unterminated GROMACS section header"));
            }
            section = trimmed[1..trimmed.len() - 1].trim().to_ascii_lowercase();
            match section.as_str() {
                "defaults" | "atomtypes" | "pairtypes" | "nonbond_params" | "moleculetype"
                | "atoms" | "bonds" | "angles" | "dihedrals" | "constraints" | "exclusions"
                | "pairs" | "system" | "molecules" | "bondtypes" | "angletypes"
                | "dihedraltypes" | "constrainttypes" | "settles" => {}
                _ => {
                    return Err(error(
                        line,
                        format!("unsupported GROMACS section [{section}]"),
                    ))
                }
            }
            if section == "moleculetype" {
                current_molecule = None;
            }
            continue;
        }
        let fields = trimmed
            .split_whitespace()
            .map(str::to_owned)
            .collect::<Vec<_>>();
        match section.as_str() {
            "defaults" => parse_defaults(line, &fields, &mut topology)?,
            "atomtypes" => {
                let atom_type = parse_atom_type(line, &fields)?;
                if atom_type_indexes
                    .insert(atom_type.name.clone(), topology.atom_types.len())
                    .is_some()
                {
                    return Err(error(
                        line,
                        format!("duplicate atom type {}", atom_type.name),
                    ));
                }
                topology.atom_types.push(atom_type);
            }
            "bondtypes" => bonded_types.add_bond(line, &fields)?,
            "angletypes" => bonded_types.add_angle(line, &fields)?,
            "dihedraltypes" => bonded_types.add_dihedral(line, &fields)?,
            "constrainttypes" => bonded_types.add_constraint(line, &fields)?,
            "pairtypes" => {
                let (key, lj) = parse_type_pair(line, &fields)?;
                insert_pair(&mut topology.pair_types, key, lj, line, "pair type")?;
            }
            "nonbond_params" => {
                let (key, lj) = parse_type_pair(line, &fields)?;
                insert_pair(
                    &mut topology.nonbond_params,
                    key,
                    lj,
                    line,
                    "nonbonded parameter",
                )?;
            }
            "moleculetype" => {
                if fields.len() != 2 {
                    return Err(error(line, "[moleculetype] requires a name and nrexcl"));
                }
                let name = fields[0].clone();
                if !molecule_names.insert(name.clone()) {
                    return Err(error(line, format!("duplicate molecule type {name}")));
                }
                let nrexcl = parse_usize(line, &fields[1], "nrexcl")?;
                let molecule = RawMolecule {
                    name,
                    nrexcl,
                    atoms: Vec::new(),
                    bonds: Vec::new(),
                    angles: Vec::new(),
                    dihedrals: Vec::new(),
                    constraints: Vec::new(),
                    exclusions: Vec::new(),
                    pairs: Vec::new(),
                };
                topology.molecules.push(molecule);
                current_molecule = Some(topology.molecules.len() - 1);
            }
            "atoms" => {
                let atom_type = fields
                    .get(1)
                    .and_then(|name| atom_type_indexes.get(name))
                    .map(|index| topology.atom_types[*index].clone());
                let molecule = current_molecule_mut(&mut topology, current_molecule, line)?;
                let expected = molecule.atoms.len() + 1;
                molecule
                    .atoms
                    .push(parse_atom(line, &fields, expected, atom_type.as_ref())?);
            }
            "bonds" | "angles" | "dihedrals" | "constraints" => {
                let index = current_molecule
                    .ok_or_else(|| error(line, "section requires a preceding [moleculetype]"))?;
                let RawTopology {
                    atom_types,
                    molecules,
                    ..
                } = &mut topology;
                let molecule = &mut molecules[index];
                let lookup = TypeLookup {
                    line,
                    atoms: &molecule.atoms,
                    atom_types,
                    atom_type_indexes: &atom_type_indexes,
                    bonded_types: &bonded_types,
                };
                match section.as_str() {
                    "bonds" => molecule.bonds.push(lookup.bond(&fields)?),
                    "angles" => molecule.angles.push(lookup.angle(&fields)?),
                    "dihedrals" => molecule.dihedrals.extend(lookup.dihedrals(&fields)?),
                    _ => molecule.constraints.push(lookup.constraint(&fields)?),
                }
            }
            "settles" => {
                let molecule = current_molecule_mut(&mut topology, current_molecule, line)?;
                molecule.constraints.extend(parse_settle(line, &fields)?);
            }
            "exclusions" => {
                let molecule = current_molecule_mut(&mut topology, current_molecule, line)?;
                parse_exclusions(line, &fields, molecule)?;
            }
            "pairs" => {
                let molecule = current_molecule_mut(&mut topology, current_molecule, line)?;
                molecule.pairs.push(parse_pair(line, &fields)?);
            }
            "system" => {
                if system_seen || topology.system_name.is_some() {
                    return Err(error(line, "duplicate [system] section"));
                }
                system_seen = true;
                topology.system_name = Some(trimmed.to_owned());
            }
            "molecules" => {
                if !system_seen {
                    return Err(error(line, "[molecules] must follow [system]"));
                }
                if molecules_seen && topology.molecule_counts.is_empty() {
                    return Err(error(line, "duplicate [molecules] section"));
                }
                molecules_seen = true;
                if fields.len() != 2 {
                    return Err(error(
                        line,
                        "[molecules] requires a molecule name and count",
                    ));
                }
                let count = parse_usize(line, &fields[1], "molecule count")?;
                if count == 0 {
                    return Err(error(line, "molecule count must be positive"));
                }
                topology.molecule_counts.push((fields[0].clone(), count));
            }
            // GROMACS force-field headers open with a banner of `*` lines.
            "" if trimmed.starts_with('*') => {}
            "" => return Err(error(line, "GROMACS data appears before any section")),
            _ => unreachable!("section was validated"),
        }
    }

    let defaults = topology
        .defaults
        .as_ref()
        .ok_or_else(|| MolError::invalid("GROMACS topology has no [defaults] section"))?;
    if defaults.nonbonded_function != 1 {
        return Err(MolError::invalid(
            "only GROMACS nonbonded function 1 (LJ) is supported",
        ));
    }
    if !matches!(defaults.combination_rule, 1..=3) {
        return Err(MolError::invalid(
            "only GROMACS combination rules 1, 2, and 3 are supported",
        ));
    }
    if !defaults.fudge_lj.is_finite() || defaults.fudge_lj < 0.0 {
        return Err(MolError::invalid("fudgeLJ must be nonnegative and finite"));
    }
    if !defaults.fudge_qq.is_finite() || defaults.fudge_qq < 0.0 {
        return Err(MolError::invalid("fudgeQQ must be nonnegative and finite"));
    }
    for atom_type in &topology.atom_types {
        if !atom_type.mass.is_finite() || atom_type.mass < 0.0 {
            return Err(MolError::invalid(format!(
                "atom type {} has invalid mass",
                atom_type.name
            )));
        }
        if !atom_type.charge.is_finite() || !atom_type.v.is_finite() || !atom_type.w.is_finite() {
            return Err(MolError::invalid(format!(
                "atom type {} has non-finite parameters",
                atom_type.name
            )));
        }
        // Zero V and W mean no Lennard-Jones interaction, as for TIP3P hydrogen.
        let (v, w) = (atom_type.v, atom_type.w);
        let valid = (v == 0.0 && w == 0.0)
            || (v > 0.0 && w >= 0.0 && (defaults.combination_rule != 1 || w > 0.0));
        if !valid {
            return Err(MolError::invalid(format!(
                "atom type {} has invalid Lennard-Jones parameters",
                atom_type.name
            )));
        }
    }
    for molecule in &topology.molecules {
        validate_molecule(molecule, &topology.atom_types, &atom_type_indexes)?;
    }
    if topology.molecule_counts.is_empty() {
        return Err(MolError::invalid(
            "GROMACS topology has no molecule instances",
        ));
    }
    Ok(topology)
}

fn parse_defaults(
    line: &SourceLine,
    fields: &[String],
    topology: &mut RawTopology,
) -> MolResult<()> {
    if topology.defaults.is_some() {
        return Err(error(line, "duplicate [defaults] section"));
    }
    if fields.len() != 5 {
        return Err(error(line, "[defaults] requires five fields"));
    }
    let gen_pairs = match fields[2].to_ascii_lowercase().as_str() {
        "yes" => true,
        "no" => false,
        _ => return Err(error(line, "gen-pairs must be yes or no")),
    };
    topology.defaults = Some(RawDefaults {
        nonbonded_function: parse_u32(line, &fields[0], "nonbonded function")?,
        combination_rule: parse_u32(line, &fields[1], "combination rule")?,
        gen_pairs,
        fudge_lj: parse_f64(line, &fields[3], "fudgeLJ")?,
        fudge_qq: parse_f64(line, &fields[4], "fudgeQQ")?,
        source: line.location(),
    });
    Ok(())
}

fn parse_atom_type(line: &SourceLine, fields: &[String]) -> MolResult<RawAtomType> {
    if !(6..=8).contains(&fields.len()) {
        return Err(error(line, "[atomtypes] requires six to eight fields"));
    }
    let name = fields[0].clone();
    let optional = &fields[1..fields.len() - 5];
    let mut bonded_type = None;
    let mut atomic_number = None;
    match optional {
        [] => {}
        [value] => {
            if let Ok(number) = value.parse::<u16>() {
                atomic_number = Some(number);
            } else {
                bonded_type = Some(value.clone());
            }
        }
        [bonded, number] => {
            bonded_type = Some(bonded.clone());
            atomic_number = Some(parse_u16(line, number, "atomic number")?);
        }
        _ => unreachable!(),
    }
    let tail = &fields[fields.len() - 5..];
    let is_atom = match tail[2].to_ascii_uppercase().as_str() {
        "A" => true,
        "S" | "V" | "D" => false,
        _ => return Err(error(line, "particle type must be A, S, V, or D")),
    };
    Ok(RawAtomType {
        name,
        is_atom,
        bonded_type,
        atomic_number,
        mass: parse_f64(line, &tail[0], "mass")?,
        charge: parse_f64(line, &tail[1], "charge")?,
        v: parse_f64(line, &tail[3], "V")?,
        w: parse_f64(line, &tail[4], "W")?,
        source: line.location(),
    })
}

fn parse_type_pair(line: &SourceLine, fields: &[String]) -> MolResult<((String, String), RawLj)> {
    if fields.len() != 5 || parse_u32(line, &fields[2], "function")? != 1 {
        return Err(error(
            line,
            "type pairs require two types, function 1, V, and W",
        ));
    }
    Ok((
        type_pair_key(&fields[0], &fields[1]),
        RawLj {
            v: parse_f64(line, &fields[3], "V")?,
            w: parse_f64(line, &fields[4], "W")?,
        },
    ))
}

fn parse_atom(
    line: &SourceLine,
    fields: &[String],
    expected: usize,
    atom_type: Option<&RawAtomType>,
) -> MolResult<RawAtom> {
    if !(6..=8).contains(&fields.len()) {
        return Err(error(
            line,
            "[atoms] requires six to eight fields; B-state columns are unsupported",
        ));
    }
    let number = parse_usize(line, &fields[0], "atom number")?;
    if number != expected {
        return Err(error(
            line,
            format!("atom numbers must be consecutive; expected {expected}, found {number}"),
        ));
    }
    let residue_number = fields[2]
        .parse::<i32>()
        .map_err(|_| error(line, format!("invalid residue number: {}", fields[2])))?;
    let _ = parse_u32(line, &fields[5], "charge group")?;
    // Omitted charge and mass come from the atom type.
    let value = |index: usize, label: &str, default: fn(&RawAtomType) -> f64| match (
        fields.get(index),
        atom_type,
    ) {
        (Some(field), _) => parse_f64(line, field, label),
        (None, Some(atom_type)) => Ok(default(atom_type)),
        (None, None) => Err(error(line, format!("unknown atom type {}", fields[1]))),
    };
    Ok(RawAtom {
        atom_type: fields[1].clone(),
        residue_number,
        residue_name: fields[3].clone(),
        name: fields[4].clone(),
        charge: value(6, "charge", |atom_type| atom_type.charge)?,
        mass: value(7, "mass", |atom_type| atom_type.mass)?,
    })
}

/// Parses one bonded entry, taking omitted parameters from the type tables.
struct TypeLookup<'a> {
    line: &'a SourceLine,
    atoms: &'a [RawAtom],
    atom_types: &'a [RawAtomType],
    atom_type_indexes: &'a HashMap<String, usize>,
    bonded_types: &'a BondedTypes,
}

impl<'a> TypeLookup<'a> {
    fn bonded_type_names<const N: usize>(&self, atoms: [usize; N]) -> MolResult<[&'a str; N]> {
        let mut names = [""; N];
        for (name, atom) in names.iter_mut().zip(atoms) {
            let atom_type = self
                .atoms
                .get(atom)
                .and_then(|atom| self.atom_type_indexes.get(&atom.atom_type))
                .map(|index| &self.atom_types[*index])
                .ok_or_else(|| error(self.line, format!("atom {} is not defined", atom + 1)))?;
            *name = atom_type.bonded_type.as_ref().unwrap_or(&atom_type.name);
        }
        Ok(names)
    }

    fn missing(&self, section: &str, names: &[&str]) -> MolError {
        error(
            self.line,
            format!("no [{section}] entry matches {}", names.join(" ")),
        )
    }

    fn bond(&self, fields: &[String]) -> MolResult<RawBond> {
        let line = self.line;
        if !matches!(fields.len(), 3 | 5) || parse_u32(line, &fields[2], "function")? != 1 {
            return Err(error(
                line,
                "only harmonic bond function 1 with zero or two parameters is supported",
            ));
        }
        let atoms = [local_atom(line, &fields[0])?, local_atom(line, &fields[1])?];
        let (equilibrium, force_constant) = if fields.len() == 5 {
            (
                parse_f64(line, &fields[3], "equilibrium bond length")?,
                parse_f64(line, &fields[4], "bond force constant")?,
            )
        } else {
            let names = self.bonded_type_names(atoms)?;
            self.bonded_types
                .bond(names)
                .ok_or_else(|| self.missing("bondtypes", &names))?
        };
        Ok(RawBond {
            first: atoms[0],
            second: atoms[1],
            equilibrium,
            force_constant,
            source: line.location(),
        })
    }

    fn angle(&self, fields: &[String]) -> MolResult<RawAngle> {
        let line = self.line;
        if !matches!(fields.len(), 4 | 6) || parse_u32(line, &fields[3], "function")? != 1 {
            return Err(error(
                line,
                "only harmonic angle function 1 with zero or two parameters is supported",
            ));
        }
        let atoms = [
            local_atom(line, &fields[0])?,
            local_atom(line, &fields[1])?,
            local_atom(line, &fields[2])?,
        ];
        let (equilibrium_degrees, force_constant) = if fields.len() == 6 {
            (
                parse_f64(line, &fields[4], "equilibrium angle")?,
                parse_f64(line, &fields[5], "angle force constant")?,
            )
        } else {
            let names = self.bonded_type_names(atoms)?;
            self.bonded_types
                .angle(names)
                .ok_or_else(|| self.missing("angletypes", &names))?
        };
        Ok(RawAngle {
            atoms,
            equilibrium_degrees,
            force_constant,
            source: line.location(),
        })
    }

    fn dihedrals(&self, fields: &[String]) -> MolResult<Vec<RawDihedral>> {
        let line = self.line;
        if !matches!(fields.len(), 5 | 8) {
            return Err(error(
                line,
                "periodic dihedrals require zero or three parameters",
            ));
        }
        let kind = match parse_u32(line, &fields[4], "function")? {
            1 | 9 => RawDihedralKind::Proper,
            4 => RawDihedralKind::Improper,
            _ => {
                return Err(error(
                    line,
                    "only dihedral functions 1, 4, and 9 are supported",
                ))
            }
        };
        let atoms = [
            local_atom(line, &fields[0])?,
            local_atom(line, &fields[1])?,
            local_atom(line, &fields[2])?,
            local_atom(line, &fields[3])?,
        ];
        let explicit;
        let parameters = if fields.len() == 8 {
            explicit = [(
                parse_f64(line, &fields[5], "dihedral phase")?,
                parse_f64(line, &fields[6], "dihedral force constant")?,
                parse_u32(line, &fields[7], "multiplicity")?,
            )];
            &explicit[..]
        } else {
            let names = self.bonded_type_names(atoms)?;
            self.bonded_types
                .dihedral(kind, names)
                .ok_or_else(|| self.missing("dihedraltypes", &names))?
        };
        if parameters
            .iter()
            .any(|(_, constant, multiplicity)| *multiplicity == 0 && *constant != 0.0)
        {
            return Err(error(line, "dihedral multiplicity must be positive"));
        }
        // Force fields use all-zero entries to state that a dihedral has no potential.
        Ok(parameters
            .iter()
            .filter(|(_, _, multiplicity)| *multiplicity != 0)
            .map(
                |&(phase_degrees, force_constant, multiplicity)| RawDihedral {
                    atoms,
                    kind,
                    phase_degrees,
                    force_constant,
                    multiplicity,
                    source: line.location(),
                },
            )
            .collect())
    }

    fn constraint(&self, fields: &[String]) -> MolResult<RawConstraint> {
        let line = self.line;
        let function = match fields.get(2) {
            Some(field) if matches!(fields.len(), 3 | 4) => parse_u32(line, field, "function")?,
            _ => {
                return Err(error(
                    line,
                    "[constraints] requires two atoms, a function, and an optional length",
                ))
            }
        };
        if !matches!(function, 1 | 2) {
            return Err(error(line, "constraint function must be 1 or 2"));
        }
        let atoms = [local_atom(line, &fields[0])?, local_atom(line, &fields[1])?];
        let distance = if let Some(field) = fields.get(3) {
            parse_f64(line, field, "constraint distance")?
        } else {
            let names = self.bonded_type_names(atoms)?;
            self.bonded_types
                .constraint(names)
                .ok_or_else(|| self.missing("constrainttypes", &names))?
        };
        Ok(RawConstraint {
            first: atoms[0],
            second: atoms[1],
            distance,
            is_bond: function == 1,
        })
    }
}

/// A rigid water: the listed oxygen and the two atoms that follow it.
fn parse_settle(line: &SourceLine, fields: &[String]) -> MolResult<[RawConstraint; 3]> {
    if fields.len() != 4 || parse_u32(line, &fields[1], "function")? != 1 {
        return Err(error(
            line,
            "[settles] requires an oxygen atom, function 1, and two distances",
        ));
    }
    let oxygen = local_atom(line, &fields[0])?;
    let bond = parse_f64(line, &fields[2], "settle O-H distance")?;
    let hydrogens = parse_f64(line, &fields[3], "settle H-H distance")?;
    let constraint = |first, second, distance, is_bond| RawConstraint {
        first,
        second,
        distance,
        is_bond,
    };
    Ok([
        constraint(oxygen, oxygen + 1, bond, true),
        constraint(oxygen, oxygen + 2, bond, true),
        constraint(oxygen + 1, oxygen + 2, hydrogens, false),
    ])
}

fn parse_exclusions(
    line: &SourceLine,
    fields: &[String],
    molecule: &mut RawMolecule,
) -> MolResult<()> {
    if fields.len() < 2 {
        return Err(error(line, "[exclusions] requires at least two atoms"));
    }
    let first = local_atom(line, &fields[0])?;
    for field in &fields[1..] {
        molecule.exclusions.push((first, local_atom(line, field)?));
    }
    Ok(())
}

fn parse_pair(line: &SourceLine, fields: &[String]) -> MolResult<RawPair> {
    let function = parse_u32(line, &fields[2], "function")?;
    let (explicit_lj, charge_scale, first_charge, second_charge) = match function {
        1 if matches!(fields.len(), 3 | 5) => {
            let explicit_lj = if fields.len() == 5 {
                Some(RawLj {
                    v: parse_f64(line, &fields[3], "V")?,
                    w: parse_f64(line, &fields[4], "W")?,
                })
            } else {
                None
            };
            (explicit_lj, None, None, None)
        }
        2 if fields.len() == 8 => {
            let charge_scale = parse_f64(line, &fields[3], "charge scale")?;
            let first_charge = parse_f64(line, &fields[4], "first charge")?;
            let second_charge = parse_f64(line, &fields[5], "second charge")?;
            (
                Some(RawLj {
                    v: parse_f64(line, &fields[6], "V")?,
                    w: parse_f64(line, &fields[7], "W")?,
                }),
                Some(charge_scale),
                Some(first_charge),
                Some(second_charge),
            )
        }
        _ => {
            return Err(error(
                line,
                "pairs require function 1 with optional V/W or function 2 with charge scale, two charges, V, and W",
            ))
        }
    };
    Ok(RawPair {
        first: local_atom(line, &fields[0])?,
        second: local_atom(line, &fields[1])?,
        explicit_lj,
        charge_scale,
        first_charge,
        second_charge,
        source: line.location(),
    })
}

fn validate_molecule(
    molecule: &RawMolecule,
    atom_types: &[RawAtomType],
    atom_type_indexes: &HashMap<String, usize>,
) -> MolResult<()> {
    if molecule.atoms.is_empty() {
        return Err(MolError::invalid(format!(
            "molecule {} contains no atoms",
            molecule.name
        )));
    }
    for atom in &molecule.atoms {
        let Some(index) = atom_type_indexes.get(&atom.atom_type) else {
            return Err(MolError::invalid(format!(
                "molecule {} references unknown atom type {}",
                molecule.name, atom.atom_type
            )));
        };
        if !atom_types[*index].is_atom {
            return Err(MolError::unsupported(format!(
                "molecule {} uses atom type {}, a virtual-site or shell particle",
                molecule.name, atom.atom_type
            )));
        }
        if !atom.mass.is_finite() || atom.mass <= 0.0 || !atom.charge.is_finite() {
            return Err(MolError::invalid(format!(
                "molecule {} has invalid atom parameters",
                molecule.name
            )));
        }
    }
    for bond in &molecule.bonds {
        validate_local_pair(molecule, bond.first, bond.second)?;
        if !bond.equilibrium.is_finite()
            || bond.equilibrium <= 0.0
            || !bond.force_constant.is_finite()
        {
            return Err(MolError::invalid("invalid harmonic bond parameters"));
        }
    }
    for angle in &molecule.angles {
        for atom in angle.atoms {
            validate_local_atom(molecule, atom)?;
        }
        if !angle.equilibrium_degrees.is_finite() || !angle.force_constant.is_finite() {
            return Err(MolError::invalid("invalid harmonic angle parameters"));
        }
    }
    for dihedral in &molecule.dihedrals {
        for atom in dihedral.atoms {
            validate_local_atom(molecule, atom)?;
        }
        if !dihedral.phase_degrees.is_finite() || !dihedral.force_constant.is_finite() {
            return Err(MolError::invalid("invalid periodic dihedral parameters"));
        }
    }
    for constraint in &molecule.constraints {
        validate_local_pair(molecule, constraint.first, constraint.second)?;
        if !constraint.distance.is_finite() || constraint.distance <= 0.0 {
            return Err(MolError::invalid("invalid constraint distance"));
        }
    }
    for (first, second) in &molecule.exclusions {
        validate_local_pair(molecule, *first, *second)?;
    }
    for pair in &molecule.pairs {
        validate_local_pair(molecule, pair.first, pair.second)?;
    }
    Ok(())
}

fn validate_local_atom(molecule: &RawMolecule, atom: usize) -> MolResult<()> {
    if atom >= molecule.atoms.len() {
        Err(MolError::invalid(format!(
            "molecule {} atom index {} is out of bounds",
            molecule.name,
            atom + 1
        )))
    } else {
        Ok(())
    }
}

fn validate_local_pair(molecule: &RawMolecule, first: usize, second: usize) -> MolResult<()> {
    validate_local_atom(molecule, first)?;
    validate_local_atom(molecule, second)?;
    if first == second {
        return Err(MolError::invalid("self interactions are invalid"));
    }
    Ok(())
}

fn current_molecule_mut<'a>(
    topology: &'a mut RawTopology,
    current: Option<usize>,
    line: &SourceLine,
) -> MolResult<&'a mut RawMolecule> {
    let index =
        current.ok_or_else(|| error(line, "section requires a preceding [moleculetype]"))?;
    topology
        .molecules
        .get_mut(index)
        .ok_or_else(|| MolError::invalid("internal molecule index is invalid"))
}

fn insert_pair(
    map: &mut HashMap<(String, String), RawLj>,
    key: (String, String),
    value: RawLj,
    line: &SourceLine,
    label: &str,
) -> MolResult<()> {
    if map.insert(key.clone(), value).is_some() {
        return Err(error(
            line,
            format!("duplicate {label} for {} and {}", key.0, key.1),
        ));
    }
    Ok(())
}

fn type_pair_key(first: &str, second: &str) -> (String, String) {
    if first <= second {
        (first.to_owned(), second.to_owned())
    } else {
        (second.to_owned(), first.to_owned())
    }
}

fn local_atom(line: &SourceLine, value: &str) -> MolResult<usize> {
    let atom = parse_usize(line, value, "atom index")?;
    if atom == 0 {
        return Err(error(line, "GROMACS atom indexes are one-based"));
    }
    Ok(atom - 1)
}

pub(super) fn parse_f64(line: &SourceLine, value: &str, field: &str) -> MolResult<f64> {
    let parsed = value
        .parse::<f64>()
        .map_err(|_| error(line, format!("invalid {field}: {value}")))?;
    if !parsed.is_finite() {
        return Err(error(line, format!("{field} must be finite")));
    }
    Ok(parsed)
}

pub(super) fn parse_u32(line: &SourceLine, value: &str, field: &str) -> MolResult<u32> {
    value
        .parse::<u32>()
        .map_err(|_| error(line, format!("invalid {field}: {value}")))
}

fn parse_u16(line: &SourceLine, value: &str, field: &str) -> MolResult<u16> {
    value
        .parse::<u16>()
        .map_err(|_| error(line, format!("invalid {field}: {value}")))
}

fn parse_usize(line: &SourceLine, value: &str, field: &str) -> MolResult<usize> {
    value
        .parse::<usize>()
        .map_err(|_| error(line, format!("invalid {field}: {value}")))
}

pub(super) fn error(line: &SourceLine, message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_path(line.path.display().to_string())
            .with_text_position(line.line, 1)
            .with_field("gromacs"),
    )
}
