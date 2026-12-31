//! `table_d<number>.xvg` files, which `mdrun -tableb` takes for function 8 dihedrals.

use std::fs;
use std::path::Path;

use mol_core::{MolError, MolResult};
use mol_model::TorsionTable;

/// Relative spacing error up to which GROMACS accepts a table.
const MAX_SPACING_ERROR: f64 = 0.005;
/// Spacing errors below this are lost in the single precision of GROMACS.
const SINGLE_PRECISION: f64 = 1.0e-6;

#[derive(Debug, Clone, PartialEq)]
pub struct GromacsDihedralTable {
    /// Number by which `[ dihedrals ]` refers to the table.
    pub number: usize,
    pub table: TorsionTable,
    pub warnings: Vec<String>,
}

impl GromacsDihedralTable {
    /// Reads a table; the file name must end in `_d<number>.xvg`, as for GROMACS.
    pub fn read_path(path: impl AsRef<Path>) -> MolResult<Self> {
        let path = path.as_ref();
        let number = table_number(path).ok_or_else(|| {
            MolError::invalid(format!(
                "the name of dihedral table {} must end in _d<number>.xvg",
                path.display()
            ))
        })?;
        let text = fs::read_to_string(path)
            .map_err(|error| MolError::io(format!("cannot read {}: {error}", path.display())))?;
        let at_path = |message: String| MolError::at_path(path.display().to_string(), message);
        let (table, spacing_error) = parse(&text).map_err(at_path)?;
        let warnings = if spacing_error > SINGLE_PRECISION {
            vec![format!(
                "the angles of {} are rounded: their spacing varies by {:.2}%, which GROMACS lets into the interpolation and the SDK does not",
                path.display(),
                100.0 * spacing_error
            )]
        } else {
            Vec::new()
        };
        Ok(Self {
            number,
            table,
            warnings,
        })
    }

    pub fn write_path(path: impl AsRef<Path>, table: &TorsionTable) -> MolResult<()> {
        let path = path.as_ref();
        fs::write(path, render(table)?)
            .map_err(|error| MolError::io(format!("cannot write {}: {error}", path.display())))
    }
}

fn table_number(path: &Path) -> Option<usize> {
    let digits = path
        .file_name()?
        .to_str()?
        .strip_suffix(".xvg")?
        .rsplit_once("_d")?
        .1;
    digits
        .bytes()
        .all(|byte| byte.is_ascii_digit())
        .then(|| digits.parse().ok())
        .flatten()
}

/// The table and the largest relative error of its spacing.
fn parse(text: &str) -> Result<(TorsionTable, f64), String> {
    let mut angles = Vec::new();
    let mut energies = Vec::new();
    let mut forces = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with(['#', '@', '&']) {
            continue;
        }
        let values = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()
            .ok()
            .filter(|values| values.iter().all(|value| value.is_finite()));
        let Some([angle, energy, force]) = values.as_deref() else {
            return Err(format!(
                "line {}: a dihedral table has three numbers: angle, energy, and force",
                index + 1
            ));
        };
        angles.push(*angle);
        energies.push(*energy);
        forces.push(*force);
    }
    if angles.len() < 2 || angles[0] != -180.0 || angles[angles.len() - 1] != 180.0 {
        return Err("the angles of a dihedral table must go from -180 to 180".to_owned());
    }
    let width = 360.0 / (angles.len() - 1) as f64;
    let spacing_error = angles
        .windows(2)
        .map(|pair| ((pair[1] - pair[0]) / width - 1.0).abs())
        .fold(0.0, f64::max);
    if spacing_error > 2.0 * MAX_SPACING_ERROR {
        return Err("the angles of a dihedral table must be equally spaced".to_owned());
    }
    if forces.iter().all(|force| *force == 0.0) && energies.iter().any(|energy| *energy != 0.0) {
        return Err("the force column is zero; GROMACS refuses such dihedral tables".to_owned());
    }
    // The force is -dV/dphi per degree.
    let slopes = forces.iter().map(|force| -force.to_degrees()).collect();
    let table = TorsionTable::new(energies, slopes).map_err(|error| error.to_string())?;
    Ok((table, spacing_error))
}

fn render(table: &TorsionTable) -> MolResult<String> {
    table.validate()?;
    let (energies, slopes) = (&table.energies_kj_per_mol, &table.slopes_kj_per_mol_rad);
    if slopes.iter().all(|slope| *slope == 0.0) && energies.iter().any(|energy| *energy != 0.0) {
        return Err(MolError::unsupported(
            "GROMACS refuses dihedral tables without any force",
        ));
    }
    let mut output = String::from("# angle (degree), energy (kJ/mol), -dV/dphi (kJ/mol/degree)\n");
    let intervals = table.intervals() as f64;
    for (index, (energy, slope)) in energies.iter().zip(slopes).enumerate() {
        let angle = (360.0 * index as f64 - 180.0 * intervals) / intervals;
        output.push_str(&format!("{angle} {energy} {}\n", -slope.to_radians()));
    }
    Ok(output)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tables_round_trip_and_follow_the_rules_of_gromacs() {
        let energies = vec![1.0, -2.5, 0.125, 4.0, 1.0, 3.0, 1.0];
        let slopes = vec![0.3, -1.0, 2.0, 0.0, 0.7, 0.1, 0.3];
        let table = TorsionTable::new(energies, slopes).unwrap();
        let (reread, spacing_error) = parse(&render(&table).unwrap()).unwrap();
        assert!(spacing_error < 1.0e-14);
        assert_eq!(reread.energies_kj_per_mol, table.energies_kj_per_mol);
        for (left, right) in reread
            .slopes_kj_per_mol_rad
            .iter()
            .zip(&table.slopes_kj_per_mol_rad)
        {
            assert!((left - right).abs() < 1.0e-15);
        }
        // One degree is pi/180 rad, and the third column is minus the slope.
        let (table, _) = parse("@ title\n-180 0 -1\n0 2 1\n180 0 -1\n").unwrap();
        assert!((table.slopes_kj_per_mol_rad[0] - 180.0 / std::f64::consts::PI).abs() < 1e-12);
        for text in [
            "",
            "-180 0 1\n",
            "0 0 1\n180 0 1\n",
            "-180 0\n180 0\n",
            "-180 0 1\n10 0 1\n180 0 1\n",
            "-180 1 0\n0 2 0\n180 1 0\n",
            "-180 x 0\n180 1 0\n",
        ] {
            assert!(parse(text).is_err(), "{text:?}");
        }
        assert!(parse("-180 0 1\n0.5 0 1\n180 0 1\n").unwrap().1 > SINGLE_PRECISION);
    }

    #[test]
    fn the_number_comes_from_the_file_name() {
        for (name, number) in [
            ("a/table_d0.xvg", Some(0)),
            ("x_d1_d13.xvg", Some(13)),
            ("table_b0.xvg", None),
            ("table_d.xvg", None),
            ("table_d1.dat", None),
            ("d1.xvg", None),
        ] {
            assert_eq!(table_number(Path::new(name)), number, "{name}");
        }
    }
}
