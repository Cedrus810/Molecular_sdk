use std::collections::{HashMap, HashSet};

use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};
use mol_model::{FixedDistanceSite, VirtualSiteGeometry};

use super::bonded::{
    ryckaert_bellemans_parameters, tabulated_parameters, BondedTypes, LeapReordering,
};
use super::preprocess::SourceLine;
use super::GromacsRestraintPotential;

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
    pub urey_bradley: Option<(f64, f64)>,
    pub source: String,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RawDihedralKind {
    Proper,
    Improper,
    ImproperHarmonic,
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
pub(crate) struct RawRyckaertBellemans {
    pub atoms: [usize; 4],
    pub coefficients: [f64; 6],
    pub source: String,
}

#[derive(Debug, Clone)]
pub(crate) struct RawTabulatedDihedral {
    pub atoms: [usize; 4],
    pub table: usize,
    pub scale: f64,
    pub source: String,
}

#[derive(Debug, Clone)]
pub(crate) struct RawPositionRestraint {
    pub atom: usize,
    pub potential: GromacsRestraintPotential,
    pub source: String,
}

/// A `[ cmaptypes ]` grid: `size x size` energies in kJ/mol, phi-major from -180 degrees.
#[derive(Debug, Clone)]
pub(crate) struct RawCmapType {
    pub size: usize,
    pub energies_kj_per_mol: Vec<f64>,
}

#[derive(Debug, Clone)]
pub(crate) struct RawCmap {
    pub atoms: [usize; 5],
    /// Index into `RawTopology::cmap_types`.
    pub grid: usize,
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
pub(crate) struct RawVirtualSite {
    pub atom: usize,
    pub parents: Vec<usize>,
    pub geometry: VirtualSiteGeometry,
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
    pub ryckaert_bellemans: Vec<RawRyckaertBellemans>,
    pub tabulated: Vec<RawTabulatedDihedral>,
    pub position_restraints: Vec<RawPositionRestraint>,
    pub cmaps: Vec<RawCmap>,
    pub constraints: Vec<RawConstraint>,
    pub virtual_sites: Vec<RawVirtualSite>,
    pub exclusions: Vec<(usize, usize)>,
    pub pairs: Vec<RawPair>,
}

#[derive(Debug, Clone)]
pub(crate) struct RawTopology {
    pub defaults: Option<RawDefaults>,
    pub atom_types: Vec<RawAtomType>,
    pub pair_types: HashMap<(String, String), RawLj>,
    pub nonbond_params: HashMap<(String, String), RawLj>,
    pub cmap_types: Vec<RawCmapType>,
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
        cmap_types: Vec::new(),
        molecules: Vec::new(),
        system_name: None,
        molecule_counts: Vec::new(),
        source_files: Vec::new(),
    };
    let mut section = String::new();
    let mut current_molecule = None;
    let mut atom_type_indexes = HashMap::<String, usize>::new();
    let mut bonded_types = BondedTypes::default();
    let mut leap_reordering = LeapReordering::default();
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
                "defaults"
                | "atomtypes"
                | "pairtypes"
                | "nonbond_params"
                | "moleculetype"
                | "atoms"
                | "bonds"
                | "angles"
                | "dihedrals"
                | "constraints"
                | "exclusions"
                | "pairs"
                | "system"
                | "molecules"
                | "bondtypes"
                | "angletypes"
                | "dihedraltypes"
                | "constrainttypes"
                | "settles"
                | "virtual_sites2"
                | "virtual_sites3"
                | "cmaptypes"
                | "cmap"
                | "position_restraints" => {}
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
            "cmaptypes" => bonded_types.add_cmap(line, &fields)?,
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
                    ryckaert_bellemans: Vec::new(),
                    tabulated: Vec::new(),
                    position_restraints: Vec::new(),
                    cmaps: Vec::new(),
                    constraints: Vec::new(),
                    virtual_sites: Vec::new(),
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
            "bonds" | "angles" | "dihedrals" | "constraints" | "cmap" => {
                let index = current_molecule
                    .ok_or_else(|| error(line, "section requires a preceding [moleculetype]"))?;
                let RawTopology {
                    atom_types,
                    molecules,
                    ..
                } = &mut topology;
                let molecule = &mut molecules[index];
                let mut lookup = TypeLookup {
                    line,
                    atoms: &molecule.atoms,
                    atom_types,
                    atom_type_indexes: &atom_type_indexes,
                    bonded_types: &bonded_types,
                    leap_reordering: &mut leap_reordering,
                };
                match section.as_str() {
                    "bonds" => molecule.bonds.push(lookup.bond(&fields)?),
                    "angles" => molecule.angles.push(lookup.angle(&fields)?),
                    "dihedrals" => {
                        if let Some(dihedral) = lookup.ryckaert_bellemans(&fields)? {
                            molecule.ryckaert_bellemans.push(dihedral);
                        } else if let Some(dihedral) = lookup.tabulated(&fields)? {
                            molecule.tabulated.push(dihedral);
                        } else {
                            molecule.dihedrals.extend(lookup.dihedrals(&fields)?);
                        }
                    }
                    "cmap" => molecule.cmaps.push(lookup.cmap(&fields)?),
                    _ => molecule.constraints.push(lookup.constraint(&fields)?),
                }
            }
            "settles" => {
                let molecule = current_molecule_mut(&mut topology, current_molecule, line)?;
                molecule.constraints.extend(parse_settle(line, &fields)?);
            }
            "virtual_sites2" | "virtual_sites3" => {
                let molecule = current_molecule_mut(&mut topology, current_molecule, line)?;
                molecule
                    .virtual_sites
                    .push(parse_virtual_site(line, &fields, section.as_str())?);
            }
            "position_restraints" => {
                let molecule = current_molecule_mut(&mut topology, current_molecule, line)?;
                molecule
                    .position_restraints
                    .push(parse_position_restraint(line, &fields)?);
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

    topology.cmap_types = bonded_types.cmap_types().to_vec();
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
    leap_reordering: &'a mut LeapReordering,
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
        let fields = without_equal_b_state(line, fields, 3, 2)?;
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
        let fields = match fields.get(3).map(String::as_str) {
            Some("1") => without_equal_b_state(line, fields, 4, 2)?,
            _ => fields,
        };
        if !matches!(fields.len(), 4 | 6 | 8) {
            return Err(error(line, "angles require zero, two, or four parameters"));
        }
        let function = parse_u32(line, &fields[3], "function")?;
        if !matches!(function, 1 | 5) {
            return Err(error(line, "only angle functions 1 and 5 are supported"));
        }
        let atoms = [
            local_atom(line, &fields[0])?,
            local_atom(line, &fields[1])?,
            local_atom(line, &fields[2])?,
        ];
        let (equilibrium_degrees, force_constant, urey_bradley) = match fields.len() {
            6 => (
                parse_f64(line, &fields[4], "equilibrium angle")?,
                parse_f64(line, &fields[5], "angle force constant")?,
                None,
            ),
            8 => {
                if function != 5 {
                    return Err(error(
                        line,
                        "angle function 1 cannot carry Urey-Bradley parameters",
                    ));
                }
                let distance = parse_f64(line, &fields[6], "Urey-Bradley distance")?;
                let constant = parse_f64(line, &fields[7], "Urey-Bradley force constant")?;
                (
                    parse_f64(line, &fields[4], "equilibrium angle")?,
                    parse_f64(line, &fields[5], "angle force constant")?,
                    (constant != 0.0).then_some((distance, constant)),
                )
            }
            _ => {
                let names = self.bonded_type_names(atoms)?;
                let angle = self
                    .bonded_types
                    .angle(names)
                    .ok_or_else(|| self.missing("angletypes", &names))?;
                (angle.0, angle.1, self.bonded_types.urey_bradley(names))
            }
        };
        Ok(RawAngle {
            atoms,
            equilibrium_degrees,
            force_constant,
            urey_bradley,
            source: line.location(),
        })
    }

    /// A function 3 or 5 dihedral; `None` for other functions.
    fn ryckaert_bellemans(&self, fields: &[String]) -> MolResult<Option<RawRyckaertBellemans>> {
        let line = self.line;
        let Some(function) = fields.get(4) else {
            return Ok(None);
        };
        let function = parse_u32(line, function, "function")?;
        if !matches!(function, 3 | 5) {
            return Ok(None);
        }
        let mut atoms = [0; 4];
        for (slot, field) in atoms.iter_mut().zip(fields) {
            *slot = local_atom(line, field)?;
        }
        let explicit = if fields.len() > 5 {
            ryckaert_bellemans_parameters(line, function, &fields[5..])?
        } else {
            None
        };
        let coefficients = match explicit {
            Some(coefficients) => coefficients,
            None => {
                let names = self.bonded_type_names(atoms)?;
                self.bonded_types
                    .ryckaert_bellemans(names)
                    .ok_or_else(|| self.missing("dihedraltypes", &names))?
            }
        };
        Ok(Some(RawRyckaertBellemans {
            atoms,
            coefficients,
            source: line.location(),
        }))
    }

    /// A function 8 dihedral; `None` for other functions.
    fn tabulated(&self, fields: &[String]) -> MolResult<Option<RawTabulatedDihedral>> {
        let line = self.line;
        let Some(function) = fields.get(4) else {
            return Ok(None);
        };
        if parse_u32(line, function, "function")? != 8 {
            return Ok(None);
        }
        let mut atoms = [0; 4];
        for (slot, field) in atoms.iter_mut().zip(fields) {
            *slot = local_atom(line, field)?;
        }
        let (table, scale) = if fields.len() > 5 {
            tabulated_parameters(line, fields, 5)?
        } else {
            let names = self.bonded_type_names(atoms)?;
            self.bonded_types
                .tabulated(names)
                .ok_or_else(|| self.missing("dihedraltypes", &names))?
        };
        Ok(Some(RawTabulatedDihedral {
            atoms,
            table,
            scale,
            source: line.location(),
        }))
    }

    fn dihedrals(&mut self, fields: &[String]) -> MolResult<Vec<RawDihedral>> {
        let line = self.line;
        if fields.len() < 5 {
            return Err(error(line, "dihedrals require four atoms and a function"));
        }
        let function = parse_u32(line, &fields[4], "function")?;
        let kind = match function {
            1 | 9 => RawDihedralKind::Proper,
            4 => RawDihedralKind::Improper,
            2 => RawDihedralKind::ImproperHarmonic,
            _ => {
                return Err(error(
                    line,
                    "only dihedral functions 1, 2, 3, 4, 5, 8, and 9 are supported",
                ))
            }
        };
        let valid_length = if function == 2 {
            matches!(fields.len(), 5 | 7)
        } else {
            matches!(fields.len(), 5 | 8)
        };
        if !valid_length {
            return Err(error(line, "invalid dihedral parameter count for function"));
        }
        let mut atoms = [
            local_atom(line, &fields[0])?,
            local_atom(line, &fields[1])?,
            local_atom(line, &fields[2])?,
            local_atom(line, &fields[3])?,
        ];
        let explicit;
        let parameters = if function == 2 {
            if fields.len() == 7 {
                explicit = [(
                    parse_f64(line, &fields[5], "improper equilibrium angle")?,
                    parse_f64(line, &fields[6], "improper force constant")?,
                    1,
                )];
            } else {
                let names = self.bonded_type_names(atoms)?;
                let matched = self
                    .bonded_types
                    .dihedral(kind, names)
                    .ok_or_else(|| self.missing("dihedraltypes", &names))?;
                explicit = [matched.parameters[0]];
            }
            &explicit[..]
        } else if fields.len() == 8 {
            explicit = [(
                parse_f64(line, &fields[5], "dihedral phase")?,
                parse_f64(line, &fields[6], "dihedral force constant")?,
                parse_u32(line, &fields[7], "multiplicity")?,
            )];
            if line.leap_reordering {
                let names = self.bonded_type_names(atoms)?;
                if let Some(matched) = self.bonded_types.dihedral(kind, names) {
                    let force_constant = matched.parameters.first().map_or(0.0, |p| p.1);
                    atoms =
                        self.leap_reordering
                            .reorder(kind, atoms, matched.types, force_constant);
                }
            }
            &explicit[..]
        } else {
            let names = self.bonded_type_names(atoms)?;
            let matched = self
                .bonded_types
                .dihedral(kind, names)
                .ok_or_else(|| self.missing("dihedraltypes", &names))?;
            if line.leap_reordering {
                let force_constant = matched.parameters.first().map_or(0.0, |p| p.1);
                atoms = self
                    .leap_reordering
                    .reorder(kind, atoms, matched.types, force_constant);
            }
            matched.parameters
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

    fn cmap(&self, fields: &[String]) -> MolResult<RawCmap> {
        let line = self.line;
        if fields.len() != 6 || parse_u32(line, &fields[5], "function")? != 1 {
            return Err(error(line, "[cmap] requires five atoms and function 1"));
        }
        let mut atoms = [0; 5];
        for (slot, field) in atoms.iter_mut().zip(fields) {
            *slot = local_atom(line, field)?;
        }
        let names = self.bonded_type_names(atoms)?;
        let grid = self
            .bonded_types
            .cmap(names)
            .ok_or_else(|| self.missing("cmaptypes", &names))?;
        Ok(RawCmap {
            atoms,
            grid,
            source: line.location(),
        })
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

/// Drops the B state of a free-energy topology when it repeats the A state, as
/// the flexible water models of GROMACS do. Such a term does not change with
/// lambda. `count` is the number of parameters after the first `start` fields.
pub(super) fn without_equal_b_state<'a>(
    line: &SourceLine,
    fields: &'a [String],
    start: usize,
    count: usize,
) -> MolResult<&'a [String]> {
    if fields.len() != start + 2 * count {
        return Ok(fields);
    }
    let (a_state, b_state) = fields[start..].split_at(count);
    for (a, b) in a_state.iter().zip(b_state) {
        if parse_f64(line, a, "parameter")? != parse_f64(line, b, "B-state parameter")? {
            return Err(error(line, "free-energy B states are not supported"));
        }
    }
    Ok(&fields[..start + count])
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

fn parse_virtual_site(
    line: &SourceLine,
    fields: &[String],
    section: &str,
) -> MolResult<RawVirtualSite> {
    let (parent_count, function_index) = match section {
        "virtual_sites2" => (2, 3),
        "virtual_sites3" => (3, 4),
        _ => unreachable!(),
    };
    if fields.len() <= function_index {
        return Err(error(line, format!("invalid [{section}] entry")));
    }
    let atom = local_atom(line, &fields[0])?;
    let parents = fields[1..=parent_count]
        .iter()
        .map(|field| local_atom(line, field))
        .collect::<MolResult<Vec<_>>>()?;
    let function = parse_u32(line, &fields[function_index], "function")?;
    let expected_parameters = match (section, function) {
        ("virtual_sites2", 1) => 1,
        ("virtual_sites2", 2) => 1,
        ("virtual_sites3", 1..=3) => 2,
        ("virtual_sites3", 4) => 3,
        _ => {
            return Err(MolError::unsupported(format!(
                "unsupported [{section}] function {function}"
            )))
        }
    };
    if fields.len() != function_index + 1 + expected_parameters {
        return Err(error(line, format!("invalid [{section}] entry")));
    }
    let parameters = fields[function_index + 1..]
        .iter()
        .map(|field| parse_f64(line, field, "virtual-site parameter"))
        .collect::<MolResult<Vec<_>>>()?;
    let geometry = match (section, function) {
        ("virtual_sites2", 1) => {
            let a = parameters[0];
            VirtualSiteGeometry::Linear {
                weights: vec![1.0 - a, a],
            }
        }
        ("virtual_sites2", 2) => {
            VirtualSiteGeometry::from_fixed_distance(FixedDistanceSite::Line {
                distance_nm: parameters[0],
            })
        }
        ("virtual_sites3", 2) => {
            VirtualSiteGeometry::from_fixed_distance(FixedDistanceSite::Plane {
                fraction: parameters[0],
                distance_nm: parameters[1],
            })
        }
        ("virtual_sites3", 3) => {
            VirtualSiteGeometry::from_fixed_distance(FixedDistanceSite::Angle {
                angle_rad: parameters[0].to_radians(),
                distance_nm: parameters[1],
            })
        }
        ("virtual_sites3", 1) => {
            let [a, b] = [parameters[0], parameters[1]];
            VirtualSiteGeometry::Linear {
                weights: vec![1.0 - a - b, a, b],
            }
        }
        ("virtual_sites3", 4) => {
            let [a, b, c] = [parameters[0], parameters[1], parameters[2]];
            VirtualSiteGeometry::OutOfPlane {
                weights: [1.0 - a - b, a, b],
                cross_coefficient: c,
            }
        }
        _ => unreachable!(),
    };
    Ok(RawVirtualSite {
        atom,
        parents,
        geometry,
    })
}

fn parse_position_restraint(
    line: &SourceLine,
    fields: &[String],
) -> MolResult<RawPositionRestraint> {
    let [atom, function, parameters @ ..] = fields else {
        return Err(error(
            line,
            "[position_restraints] requires an atom and a function",
        ));
    };
    let potential = match (parse_u32(line, function, "function")?, parameters) {
        (1, [x, y, z]) => {
            let constant = |field| parse_f64(line, field, "position restraint force constant");
            GromacsRestraintPotential::Harmonic {
                force_constants_kj_per_mol_nm2: [constant(x)?, constant(y)?, constant(z)?],
            }
        }
        (2, [geometry, radius, constant]) => {
            let axes = match parse_u32(line, geometry, "restraint geometry")? {
                1 => [true; 3],
                2 | 8 => [true, true, false],
                3 => [true, false, false],
                4 => [false, true, false],
                5 => [false, false, true],
                6 => [false, true, true],
                7 => [true, false, true],
                other => {
                    return Err(error(
                        line,
                        format!("unknown flat-bottom restraint geometry {other}"),
                    ))
                }
            };
            let radius = parse_f64(line, radius, "restraint radius")?;
            GromacsRestraintPotential::FlatBottom {
                axes,
                radius_nm: radius.abs(),
                inverted: radius < 0.0,
                force_constant_kj_per_mol_nm2: parse_f64(
                    line,
                    constant,
                    "position restraint force constant",
                )?,
            }
        }
        (1 | 2, _) => {
            return Err(error(
                line,
                "[position_restraints] requires three parameters after the function",
            ))
        }
        (other, _) => {
            return Err(error(
                line,
                format!("position restraint function {other} is not supported"),
            ))
        }
    };
    Ok(RawPositionRestraint {
        atom: local_atom(line, atom)?,
        potential,
        source: line.location(),
    })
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
    if fields.len() < 3 {
        return Err(error(line, "[pairs] requires two atoms and a function"));
    }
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
    let site_atoms = molecule
        .virtual_sites
        .iter()
        .map(|site| site.atom)
        .collect::<HashSet<_>>();
    for (index, atom) in molecule.atoms.iter().enumerate() {
        let Some(type_index) = atom_type_indexes.get(&atom.atom_type) else {
            return Err(MolError::invalid(format!(
                "molecule {} references unknown atom type {}",
                molecule.name, atom.atom_type
            )));
        };
        let atom_type = &atom_types[*type_index];
        if !atom_type.is_atom && !site_atoms.contains(&index) {
            return Err(MolError::unsupported(format!(
                "molecule {} uses atom type {}, a virtual-site or shell particle",
                molecule.name, atom.atom_type
            )));
        }
        if !atom.mass.is_finite() || !atom.charge.is_finite() {
            return Err(MolError::invalid(format!(
                "molecule {} has invalid atom parameters",
                molecule.name
            )));
        }
        if site_atoms.contains(&index) {
            if atom.mass != 0.0 {
                return Err(MolError::invalid("virtual-site atoms must have zero mass"));
            }
        } else if atom.mass <= 0.0 {
            return Err(MolError::invalid(format!(
                "molecule {} has invalid atom parameters",
                molecule.name
            )));
        }
    }
    for site in &molecule.virtual_sites {
        validate_local_atom(molecule, site.atom)?;
        if site.parents.is_empty() || site.parents.contains(&site.atom) {
            return Err(MolError::invalid("invalid virtual-site parent list"));
        }
        let unique = site.parents.iter().copied().collect::<HashSet<_>>();
        if unique.len() != site.parents.len() {
            return Err(MolError::invalid("virtual-site parents must be unique"));
        }
        for parent in &site.parents {
            validate_local_atom(molecule, *parent)?;
        }
        site.geometry.validate()?;
        if site.geometry.parent_count() != site.parents.len() {
            return Err(MolError::invalid(
                "virtual-site geometry and parent count disagree",
            ));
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
    for dihedral in &molecule.ryckaert_bellemans {
        for atom in dihedral.atoms {
            validate_local_atom(molecule, atom)?;
        }
    }
    for dihedral in &molecule.tabulated {
        for atom in dihedral.atoms {
            validate_local_atom(molecule, atom)?;
        }
    }
    for restraint in &molecule.position_restraints {
        validate_local_atom(molecule, restraint.atom)?;
    }
    for cmap in &molecule.cmaps {
        for atom in cmap.atoms {
            validate_local_atom(molecule, atom)?;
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

pub(super) fn parse_usize(line: &SourceLine, value: &str, field: &str) -> MolResult<usize> {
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
