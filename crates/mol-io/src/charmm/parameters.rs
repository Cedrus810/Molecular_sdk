//! CHARMM parameter-file parser for the protein/water subset.

use std::collections::HashMap;

use mol_core::{MolError, MolResult};

use super::read_text;

const KCAL_TO_KJ: f64 = 4.184;
const ANGSTROM_TO_NM: f64 = 0.1;
const HARMONIC_ANGSTROM_TO_NM2: f64 = KCAL_TO_KJ / (ANGSTROM_TO_NM * ANGSTROM_TO_NM);

#[derive(Debug, Clone)]
pub(crate) struct BondParam {
    pub types: [String; 2],
    pub force_constant: f64,
    pub equilibrium: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct AngleParam {
    pub types: [String; 3],
    pub force_constant: f64,
    pub equilibrium_degrees: f64,
    pub ub_force_constant: Option<f64>,
    pub ub_equilibrium: Option<f64>,
}

#[derive(Debug, Clone)]
pub(crate) struct DihedralParam {
    pub types: [String; 4],
    pub force_constant: f64,
    pub periodicity: u32,
    pub phase_degrees: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct ImproperParam {
    pub types: [String; 4],
    pub force_constant: f64,
    pub equilibrium_degrees: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct CmapParam {
    pub types: [String; 8],
    pub size: usize,
    pub energies_kj_per_mol: Vec<f64>,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct NonbondedParam {
    pub epsilon_kj_per_mol: f64,
    pub sigma_nm: f64,
    pub epsilon14_kj_per_mol: f64,
    pub sigma14_nm: f64,
}

#[derive(Debug, Clone)]
pub(crate) struct NbfixParam {
    pub epsilon_kj_per_mol: f64,
    pub sigma_nm: f64,
    pub epsilon14_kj_per_mol: f64,
    pub sigma14_nm: f64,
}

#[derive(Debug, Default)]
pub(crate) struct CharmmParameters {
    pub bonds: Vec<BondParam>,
    pub angles: Vec<AngleParam>,
    pub dihedrals: Vec<DihedralParam>,
    dihedral_positions: HashMap<([String; 4], u32), usize>,
    pub impropers: Vec<ImproperParam>,
    pub cmaps: Vec<CmapParam>,
    pub nonbonded: HashMap<String, NonbondedParam>,
    /// Keyed by the two types in alphabetical order.
    pub nbfix: HashMap<(String, String), NbfixParam>,
}

impl CharmmParameters {
    pub fn read(paths: &[std::path::PathBuf], max_input_bytes: usize) -> MolResult<Self> {
        let mut parameters = Self::default();
        for path in paths {
            let text = read_text(path, max_input_bytes)?;
            parameters.parse_text(&text, &path.display().to_string())?;
        }
        Ok(parameters)
    }

    fn parse_text(&mut self, text: &str, source: &str) -> MolResult<()> {
        let lines = logical_lines(text);
        let mut section = "";
        let mut index = 0_usize;
        while index < lines.len() {
            let line = lines[index].trim();
            index += 1;
            if line.is_empty() {
                continue;
            }
            if let Some(name) = section_header(line) {
                section = name;
                continue;
            }
            // CHARMM ignores case.
            let fields = line
                .split_whitespace()
                .map(str::to_ascii_uppercase)
                .collect::<Vec<_>>();
            match section {
                "BONDS" => self.bonds.push(parse_bond(&fields, source)?),
                "ANGLES" => self.angles.push(parse_angle(&fields, source)?),
                "DIHEDRALS" => self.add_dihedral(parse_dihedral(&fields, source)?),
                "IMPROPER" => self.impropers.push(parse_improper(&fields, source)?),
                "CMAP" => {
                    let (param, consumed) = parse_cmap(&lines, index - 1, source)?;
                    index += consumed;
                    self.cmaps.push(param);
                }
                "NONBONDED" => {
                    let (name, param) = parse_nonbonded(&fields, source)?;
                    self.nonbonded.insert(name, param);
                }
                "NBFIX" => {
                    let (key, param) = parse_nbfix(&fields, source)?;
                    self.nbfix.insert(key, param);
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// Dihedrals with the same types add up unless they repeat a periodicity;
    /// then the later one replaces the earlier one, as for every other term.
    fn add_dihedral(&mut self, param: DihedralParam) {
        let mut reversed = param.types.clone();
        reversed.reverse();
        let key = param.types.clone().min(reversed);
        let position = *self
            .dihedral_positions
            .entry((key, param.periodicity))
            .or_insert(self.dihedrals.len());
        if let Some(existing) = self.dihedrals.get_mut(position) {
            *existing = param;
        } else {
            self.dihedrals.push(param);
        }
    }

    pub fn bond(&self, types: [&str; 2]) -> MolResult<&BondParam> {
        best_match(&self.bonds, types, |param| &param.types, true).ok_or_else(|| {
            MolError::invalid(format!(
                "no CHARMM bond parameter matches {} {}",
                types[0], types[1]
            ))
        })
    }

    pub fn angle(&self, types: [&str; 3]) -> MolResult<&AngleParam> {
        best_match(&self.angles, types, |param| &param.types, true).ok_or_else(|| {
            MolError::invalid(format!(
                "no CHARMM angle parameter matches {} {} {}",
                types[0], types[1], types[2]
            ))
        })
    }

    pub fn dihedrals(&self, types: [&str; 4]) -> MolResult<Vec<&DihedralParam>> {
        let mut best = None::<(usize, Vec<&DihedralParam>)>;
        for param in &self.dihedrals {
            let forward = exact_matches(&param.types, types);
            let mut reversed = param.types.clone();
            reversed.reverse();
            let backward = exact_matches(&reversed, types);
            let score = forward.max(backward);
            let Some(score) = score else { continue };
            match &mut best {
                Some((previous, _)) if score < *previous => {}
                Some((previous, params)) if score == *previous => params.push(param),
                _ => best = Some((score, vec![param])),
            }
        }
        best.map(|(_, params)| params).ok_or_else(|| {
            MolError::invalid(format!(
                "no CHARMM dihedral parameter matches {} {} {} {}",
                types[0], types[1], types[2], types[3]
            ))
        })
    }

    pub fn improper(&self, types: [&str; 4]) -> MolResult<&ImproperParam> {
        // CHARMM matches the four types in order or reversed. PSF files of other
        // programs may list the outer atoms in another order.
        if let Some(param) = best_match(&self.impropers, types, |param| &param.types, true) {
            return Ok(param);
        }
        let mut best = None::<(usize, &ImproperParam)>;
        for [first, third, fourth] in [
            [0, 2, 3],
            [0, 3, 2],
            [2, 0, 3],
            [2, 3, 0],
            [3, 0, 2],
            [3, 2, 0],
        ] {
            let candidate = [types[first], types[1], types[third], types[fourth]];
            for param in &self.impropers {
                if let Some(score) = exact_matches(&param.types, candidate) {
                    if best.as_ref().is_none_or(|(previous, _)| score > *previous) {
                        best = Some((score, param));
                    }
                }
            }
        }
        best.map(|(_, param)| param).ok_or_else(|| {
            MolError::invalid(format!(
                "no CHARMM improper parameter matches {} {} {} {}",
                types[0], types[1], types[2], types[3]
            ))
        })
    }

    pub fn cmap(&self, types: [&str; 8]) -> MolResult<&CmapParam> {
        best_match(&self.cmaps, types, |param| &param.types, false)
            .ok_or_else(|| MolError::invalid("no CHARMM CMAP parameter matches the cross-term"))
    }

    pub fn nonbonded(&self, atom_type: &str) -> MolResult<NonbondedParam> {
        self.nonbonded.get(atom_type).copied().ok_or_else(|| {
            MolError::invalid(format!(
                "no CHARMM nonbonded parameter for atom type {atom_type}"
            ))
        })
    }
}

fn best_match<'a, T, F, const N: usize>(
    entries: &'a [T],
    types: [&str; N],
    pattern_of: F,
    allow_reverse: bool,
) -> Option<&'a T>
where
    F: Fn(&T) -> &[String; N],
{
    let mut best = None::<(usize, &T)>;
    for entry in entries {
        let pattern = pattern_of(entry);
        let reversed = {
            let mut reversed = pattern.clone();
            reversed.reverse();
            reversed
        };
        let mut score = exact_matches(pattern, types);
        if allow_reverse {
            if let Some(reversed_score) = exact_matches(&reversed, types) {
                score = Some(score.unwrap_or(0).max(reversed_score));
            }
        }
        if let Some(score) = score {
            // Later entries replace earlier ones.
            if best.is_none_or(|(previous, _)| score >= previous) {
                best = Some((score, entry));
            }
        }
    }
    best.map(|(_, entry)| entry)
}

fn exact_matches<const N: usize>(pattern: &[String; N], actual: [&str; N]) -> Option<usize> {
    let mut score = 0;
    for (pattern, actual) in pattern.iter().zip(actual) {
        if pattern == actual {
            score += 1;
        } else if pattern != "X" {
            return None;
        }
    }
    Some(score)
}

/// Recognizes section headers, which CHARMM identifies by four letters. Headers
/// other than these three stand alone, unlike the RTF statements `BOND A B`.
fn section_header(line: &str) -> Option<&'static str> {
    let mut words = line.split_whitespace();
    let first = words.next()?.to_ascii_uppercase();
    let alone = words.next().is_none();
    let is = |prefix: &str| first.starts_with(prefix);
    if is("NBFI") {
        Some("NBFIX")
    } else if is("NONB") || is("NBON") {
        Some("NONBONDED")
    } else if is("HBON") {
        Some("")
    } else if !alone {
        None
    } else if is("BOND") {
        Some("BONDS")
    } else if is("ANGL") || is("THET") {
        Some("ANGLES")
    } else if is("DIHE") || first == "PHI" {
        Some("DIHEDRALS")
    } else if is("IMPR") || is("IMPH") {
        Some("IMPROPER")
    } else if first == "CMAP" {
        Some("CMAP")
    } else if first == "ATOMS" || first == "END" {
        // A stream file may hold further parameter blocks after END.
        Some("")
    } else {
        None
    }
}

fn logical_lines(text: &str) -> Vec<String> {
    let mut lines = Vec::new();
    let mut pending = String::new();
    for raw in text.lines() {
        let without_comment = raw.split('!').next().unwrap_or("").trim_end();
        if without_comment.ends_with('-') {
            pending.push_str(without_comment.trim_end_matches('-'));
            pending.push(' ');
        } else {
            pending.push_str(without_comment);
            lines.push(std::mem::take(&mut pending));
        }
    }
    if !pending.is_empty() {
        lines.push(pending);
    }
    lines
}

fn number(fields: &[String], index: usize, source: &str) -> MolResult<f64> {
    fields
        .get(index)
        .and_then(|value| value.parse().ok())
        .ok_or_else(|| {
            MolError::invalid(format!(
                "{source}: missing or invalid numeric field {index}"
            ))
        })
}

fn parse_bond(fields: &[String], source: &str) -> MolResult<BondParam> {
    if fields.len() < 4 {
        return Err(MolError::invalid(format!("{source}: invalid BONDS record")));
    }
    Ok(BondParam {
        types: [fields[0].clone(), fields[1].clone()],
        force_constant: number(fields, 2, source)? * HARMONIC_ANGSTROM_TO_NM2 * 2.0,
        equilibrium: number(fields, 3, source)? * ANGSTROM_TO_NM,
    })
}

fn parse_angle(fields: &[String], source: &str) -> MolResult<AngleParam> {
    if fields.len() < 5 {
        return Err(MolError::invalid(format!(
            "{source}: invalid ANGLES record"
        )));
    }
    let ub_force_constant = (fields.len() >= 7)
        .then(|| number(fields, 5, source))
        .transpose()?;
    let ub_equilibrium = (fields.len() >= 7)
        .then(|| number(fields, 6, source))
        .transpose()?;
    Ok(AngleParam {
        types: [fields[0].clone(), fields[1].clone(), fields[2].clone()],
        force_constant: number(fields, 3, source)? * KCAL_TO_KJ * 2.0,
        equilibrium_degrees: number(fields, 4, source)?,
        ub_force_constant: ub_force_constant.map(|value| value * HARMONIC_ANGSTROM_TO_NM2 * 2.0),
        ub_equilibrium: ub_equilibrium.map(|value| value * ANGSTROM_TO_NM),
    })
}

fn parse_dihedral(fields: &[String], source: &str) -> MolResult<DihedralParam> {
    if fields.len() < 7 {
        return Err(MolError::invalid(format!(
            "{source}: invalid DIHEDRALS record"
        )));
    }
    let periodicity = number(fields, 5, source)? as u32;
    if periodicity == 0 {
        return Err(MolError::invalid(format!(
            "{source}: dihedral periodicity must be positive"
        )));
    }
    Ok(DihedralParam {
        types: [
            fields[0].clone(),
            fields[1].clone(),
            fields[2].clone(),
            fields[3].clone(),
        ],
        force_constant: number(fields, 4, source)? * KCAL_TO_KJ,
        periodicity,
        phase_degrees: number(fields, 6, source)?,
    })
}

fn parse_improper(fields: &[String], source: &str) -> MolResult<ImproperParam> {
    if fields.len() < 7 {
        return Err(MolError::invalid(format!(
            "{source}: invalid IMPROPER record"
        )));
    }
    Ok(ImproperParam {
        types: [
            fields[0].clone(),
            fields[1].clone(),
            fields[2].clone(),
            fields[3].clone(),
        ],
        force_constant: number(fields, 4, source)? * KCAL_TO_KJ * 2.0,
        equilibrium_degrees: number(fields, 6, source)?,
    })
}

fn parse_cmap(lines: &[String], start: usize, source: &str) -> MolResult<(CmapParam, usize)> {
    let header = lines[start].split_whitespace().collect::<Vec<_>>();
    if header.len() < 9 {
        return Err(MolError::invalid(format!("{source}: invalid CMAP header")));
    }
    let size = header[8]
        .parse::<usize>()
        .map_err(|_| MolError::invalid(format!("{source}: invalid CMAP resolution")))?;
    if size < 4 {
        return Err(MolError::invalid(format!(
            "{source}: CMAP resolution is too small"
        )));
    }
    let expected = size * size;
    let mut energies = Vec::with_capacity(expected);
    let mut cursor = start + 1;
    while cursor < lines.len() && energies.len() < expected {
        if section_header(&lines[cursor]).is_some() {
            break;
        }
        for field in lines[cursor].split_whitespace() {
            if let Ok(value) = field.parse::<f64>() {
                energies.push(value * KCAL_TO_KJ);
            } else if !field.starts_with('!') {
                return Err(MolError::invalid(format!("{source}: invalid CMAP energy")));
            }
        }
        cursor += 1;
    }
    if energies.len() != expected {
        return Err(MolError::invalid(format!(
            "{source}: CMAP expects {expected} energies, found {}",
            energies.len()
        )));
    }
    Ok((
        CmapParam {
            types: std::array::from_fn(|index| header[index].to_ascii_uppercase()),
            size,
            energies_kj_per_mol: energies,
        },
        cursor - start - 1,
    ))
}

fn parse_nonbonded(fields: &[String], source: &str) -> MolResult<(String, NonbondedParam)> {
    if fields.len() < 4 {
        return Err(MolError::invalid(format!(
            "{source}: invalid NONBONDED record"
        )));
    }
    let epsilon = -number(fields, 2, source)?;
    let rmin_half = number(fields, 3, source)?;
    let (epsilon14, rmin_half14) = if fields.len() >= 7 {
        (-number(fields, 5, source)?, number(fields, 6, source)?)
    } else {
        (epsilon, rmin_half)
    };
    Ok((
        fields[0].clone(),
        NonbondedParam {
            epsilon_kj_per_mol: epsilon * KCAL_TO_KJ,
            sigma_nm: sigma_from_rmin_half(rmin_half),
            epsilon14_kj_per_mol: epsilon14 * KCAL_TO_KJ,
            sigma14_nm: sigma_from_rmin_half(rmin_half14),
        },
    ))
}

fn parse_nbfix(fields: &[String], source: &str) -> MolResult<((String, String), NbfixParam)> {
    if fields.len() < 4 {
        return Err(MolError::invalid(format!("{source}: invalid NBFIX record")));
    }
    let epsilon = -number(fields, 2, source)?;
    let rmin = number(fields, 3, source)?;
    if fields[..2]
        .iter()
        .any(|name| name.contains(['*', '%', '#', '+']))
    {
        return Err(MolError::unsupported(format!(
            "{source}: wildcards in NBFIX are not supported"
        )));
    }
    // The optional 1-4 values default to the ordinary ones.
    let (epsilon14, rmin14) = if fields.len() >= 6 {
        (-number(fields, 4, source)?, number(fields, 5, source)?)
    } else {
        (epsilon, rmin)
    };
    let (first, second) = (fields[0].clone(), fields[1].clone());
    Ok((
        (first.clone().min(second.clone()), first.max(second)),
        NbfixParam {
            epsilon_kj_per_mol: epsilon * KCAL_TO_KJ,
            sigma_nm: sigma_from_rmin_half(rmin / 2.0),
            epsilon14_kj_per_mol: epsilon14 * KCAL_TO_KJ,
            sigma14_nm: sigma_from_rmin_half(rmin14 / 2.0),
        },
    ))
}

fn sigma_from_rmin_half(rmin_half: f64) -> f64 {
    2.0 * rmin_half * 2.0_f64.powf(-1.0 / 6.0) * ANGSTROM_TO_NM
}
