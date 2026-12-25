use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use mol_core::{Diagnostic, DiagnosticCode, Length, MolError, MolResult};
use mol_model::{
    BoundaryCondition, ForceSwitch, LongRangeElectrostatics, PotentialSwitch, SimulationSettings,
};

#[derive(Debug, Clone, PartialEq)]
pub struct GromacsMdp {
    pub settings: SimulationSettings,
    pub values: BTreeMap<String, String>,
    pub warnings: Vec<String>,
}

impl GromacsMdp {
    pub fn read_path(path: impl AsRef<Path>) -> MolResult<Self> {
        let path = path.as_ref();
        let text = fs::read_to_string(path).map_err(|error| {
            MolError::invalid(format!(
                "cannot read GROMACS MDP {}: {error}",
                path.display()
            ))
        })?;
        Self::parse(&text, path)
    }

    fn parse(text: &str, path: &Path) -> MolResult<Self> {
        let mut values = BTreeMap::new();
        for (index, line) in logical_lines(text).iter().enumerate() {
            let line = strip_comment(line).trim().to_owned();
            if line.is_empty() {
                continue;
            }
            let Some((key, value)) = line.split_once('=') else {
                return Err(mdp_error(
                    path,
                    index + 1,
                    "MDP entries require key = value",
                ));
            };
            let key = key.trim().to_ascii_lowercase();
            let value = value.trim().to_owned();
            if key.is_empty() || value.is_empty() {
                return Err(mdp_error(
                    path,
                    index + 1,
                    "MDP key and value must not be empty",
                ));
            }
            if values.insert(key.clone(), value).is_some() {
                return Err(mdp_error(
                    path,
                    index + 1,
                    format!("duplicate MDP key {key}"),
                ));
            }
        }

        let mut warnings = Vec::new();
        let boundary = match values
            .get("pbc")
            .map(|value| value.to_ascii_lowercase())
            .as_deref()
        {
            None => BoundaryCondition::Unknown,
            Some("none" | "no") => BoundaryCondition::NonPeriodic,
            Some("xy" | "xyz") => BoundaryCondition::Periodic,
            Some(value) => {
                return Err(MolError::invalid(format!(
                    "unsupported GROMACS pbc value {value}"
                )))
            }
        };
        let long_range_electrostatics = match values
            .get("coulombtype")
            .map(|value| value.to_ascii_lowercase())
            .as_deref()
        {
            None => LongRangeElectrostatics::Unknown,
            Some("none") => LongRangeElectrostatics::None,
            Some("cut-off") => LongRangeElectrostatics::Cutoff,
            Some("pme") => LongRangeElectrostatics::Pme,
            Some("reaction-field") => LongRangeElectrostatics::ReactionField,
            Some("ewald") => {
                return Err(MolError::invalid(
                    "GROMACS Ewald is not representable by the current Hamiltonian settings",
                ))
            }
            Some(value) => {
                return Err(MolError::invalid(format!(
                    "unsupported GROMACS coulombtype value {value}"
                )))
            }
        };
        let rvdw = parse_optional_length(values.get("rvdw"), "rvdw", path)?;
        let rcoulomb = parse_optional_length(values.get("rcoulomb"), "rcoulomb", path)?;
        let cutoff = match (rvdw, rcoulomb) {
            (Some(first), Some(second)) if (first.as_nm() - second.as_nm()).abs() <= 1.0e-12 => {
                Some(first)
            }
            (Some(_), Some(_)) => {
                warnings.push(
                    "rvdw and rcoulomb differ; no single Hamiltonian cutoff was inferred"
                        .to_owned(),
                );
                None
            }
            (Some(value), None) | (None, Some(value)) => Some(value),
            (None, None) => None,
        };
        let (force_switch, lj_potential_switch) = match values
            .get("vdw-modifier")
            .map(|value| value.to_ascii_lowercase())
            .as_deref()
        {
            None | Some("potential-shift") => (ForceSwitch::None, PotentialSwitch::Shift),
            Some("none") => (ForceSwitch::None, PotentialSwitch::None),
            Some("force-switch") => (ForceSwitch::Switch, PotentialSwitch::None),
            Some("potential-switch") => (ForceSwitch::None, PotentialSwitch::Switch),
            Some(value) => {
                return Err(MolError::invalid(format!(
                    "unsupported GROMACS vdw-modifier value {value}"
                )))
            }
        };
        let coulomb_potential_switch = match values
            .get("coulomb-modifier")
            .map(|value| value.to_ascii_lowercase())
            .as_deref()
        {
            None | Some("potential-shift") => PotentialSwitch::Shift,
            Some("none") => PotentialSwitch::None,
            Some(value) => {
                return Err(MolError::invalid(format!(
                    "unsupported GROMACS coulomb-modifier value {value}"
                )))
            }
        };
        let switching = force_switch != ForceSwitch::None
            || lj_potential_switch == PotentialSwitch::Switch
            || coulomb_potential_switch == PotentialSwitch::Switch;
        let switch_distance =
            parse_optional_switch_distance(values.get("rvdw-switch"), "rvdw-switch", path)?;
        if switching {
            let distance = switch_distance.ok_or_else(|| {
                MolError::invalid("GROMACS switching requires an rvdw-switch distance")
            })?;
            if cutoff.is_some_and(|cutoff| distance.as_nm() >= cutoff.as_nm()) {
                return Err(MolError::invalid(
                    "rvdw-switch must be smaller than the interaction cutoff",
                ));
            }
        } else if switch_distance.is_some() {
            warnings.push(
                "rvdw-switch is set but no switching modifier is active; the distance was ignored"
                    .to_owned(),
            );
        }
        let dielectric_constant =
            parse_optional_dielectric(values.get("epsilon-r"), "epsilon-r", path)?.unwrap_or(1.0);
        let reaction_field_dielectric_constant =
            match parse_optional_dielectric(values.get("epsilon-rf"), "epsilon-rf", path)? {
                Some(value) => Some(value),
                None if long_range_electrostatics == LongRangeElectrostatics::ReactionField => {
                    Some(0.0)
                }
                None => None,
            };
        if values
            .get("dispcorr")
            .is_some_and(|value| !value.eq_ignore_ascii_case("no"))
        {
            warnings.push(
                "long-range dispersion correction is not represented by the current IR".to_owned(),
            );
        }
        if values
            .get("vdwtype")
            .is_some_and(|value| !value.eq_ignore_ascii_case("cut-off"))
        {
            warnings.push("non-cut-off vdwtype is not represented by the current IR".to_owned());
        }
        if values
            .get("constraints")
            .is_some_and(|value| !value.eq_ignore_ascii_case("none"))
        {
            warnings.push(
                "constraint algorithm settings are not represented by the current IR".to_owned(),
            );
        }

        Ok(Self {
            settings: SimulationSettings {
                boundary,
                long_range_electrostatics,
                cutoff,
                force_switch,
                lj_potential_switch,
                coulomb_potential_switch,
                switch_distance: if switching { switch_distance } else { None },
                dielectric_constant: Some(dielectric_constant),
                reaction_field_dielectric_constant,
            },
            values,
            warnings,
        })
    }
}

fn parse_optional_length(
    value: Option<&String>,
    field: &str,
    path: &Path,
) -> MolResult<Option<Length>> {
    let Some(value) = value else {
        return Ok(None);
    };
    let parsed = value
        .parse::<f64>()
        .map_err(|_| mdp_error(path, 1, format!("invalid {field} value {value}")))?;
    if !parsed.is_finite() || parsed <= 0.0 {
        return Err(mdp_error(
            path,
            1,
            format!("{field} must be positive and finite"),
        ));
    }
    Length::from_nm(parsed)
        .map(Some)
        .map_err(|error| mdp_error(path, 1, format!("invalid {field}: {error}")))
}

fn parse_optional_switch_distance(
    value: Option<&String>,
    field: &str,
    path: &Path,
) -> MolResult<Option<Length>> {
    let Some(value) = value else {
        return Ok(None);
    };
    let parsed = value
        .parse::<f64>()
        .map_err(|_| mdp_error(path, 1, format!("invalid {field} value {value}")))?;
    if !parsed.is_finite() || parsed < 0.0 {
        return Err(mdp_error(
            path,
            1,
            format!("{field} must be nonnegative and finite"),
        ));
    }
    if parsed == 0.0 {
        return Ok(None);
    }
    Length::from_nm(parsed)
        .map(Some)
        .map_err(|error| mdp_error(path, 1, format!("invalid {field}: {error}")))
}

fn parse_optional_dielectric(
    value: Option<&String>,
    field: &str,
    path: &Path,
) -> MolResult<Option<f64>> {
    let Some(value) = value else {
        return Ok(None);
    };
    let parsed = value
        .parse::<f64>()
        .map_err(|_| mdp_error(path, 1, format!("invalid {field} value {value}")))?;
    if !parsed.is_finite() || parsed < 0.0 {
        return Err(mdp_error(
            path,
            1,
            format!("{field} must be nonnegative and finite; zero means infinity"),
        ));
    }
    Ok(Some(parsed))
}

fn logical_lines(text: &str) -> Vec<String> {
    let mut lines = Vec::new();
    let mut buffer = String::new();
    for physical in text.lines() {
        let mut line = physical.to_owned();
        if line.ends_with('\\') {
            line.pop();
            buffer.push_str(&line);
            buffer.push(' ');
            continue;
        }
        buffer.push_str(&line);
        lines.push(std::mem::take(&mut buffer));
    }
    if !buffer.is_empty() {
        lines.push(buffer);
    }
    lines
}

fn strip_comment(line: &str) -> String {
    let mut quote = None;
    for (index, character) in line.char_indices() {
        if let Some(active_quote) = quote {
            if character == active_quote {
                quote = None;
            }
        } else if matches!(character, '\'' | '"') {
            quote = Some(character);
        } else if character == ';' {
            return line[..index].to_owned();
        }
    }
    line.to_owned()
}

fn mdp_error(path: &Path, line: usize, message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_path(path.display().to_string())
            .with_text_position(line, 1)
            .with_field("gromacs.mdp"),
    )
}
