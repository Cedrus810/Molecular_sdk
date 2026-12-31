//! Tabulated torsions as `CustomCompoundBondForce`. `CustomTorsionForce` takes no
//! tables, and a continuous function would be another spline, so a discrete function
//! holds the four coefficients of every interval.

use mol_core::{MolError, MolResult};
use mol_model::TorsionTable;

const PREFIX: &str = "k*(c(4*i)+e*(c(4*i+1)+e*(c(4*i+2)+e*c(4*i+3)))); e=x-i; i=floor(x); x=";
const SUFFIX: &str = "*(dihedral(p1,p2,p3,p4)+pi)/(2*pi); pi=3.141592653589793";
/// Allowed difference between stored and recomputed coefficients, relative to the
/// largest one: far above double rounding, far below single precision.
const TOLERANCE: f64 = 1.0e-9;

pub(super) fn expression(table: &TorsionTable) -> String {
    format!("{PREFIX}{}{SUFFIX}", table.intervals())
}

/// The table of a force with this energy expression and these function values.
pub(super) fn from_force(energy: &str, values: &[f64]) -> MolResult<TorsionTable> {
    let intervals = energy
        .strip_prefix(PREFIX)
        .and_then(|rest| rest.strip_suffix(SUFFIX))
        .and_then(|number| number.parse::<usize>().ok())
        .filter(|intervals| *intervals > 0)
        .ok_or_else(|| {
            MolError::unsupported("unsupported CustomCompoundBondForce energy expression")
        })?;
    let (rows, rest) = values.as_chunks::<4>();
    if !rest.is_empty() || rows.len() != intervals + 1 {
        return Err(MolError::invalid(
            "the table of a CustomCompoundBondForce does not fit its energy expression",
        ));
    }
    let width = std::f64::consts::TAU / intervals as f64;
    let table = TorsionTable::new(
        rows.iter().map(|row| row[0]).collect(),
        rows.iter().map(|row| row[1] / width).collect(),
    )?;
    let largest = values
        .iter()
        .fold(0.0_f64, |size, value| size.max(value.abs()));
    let recomputed = table.coefficients();
    if recomputed
        .as_flattened()
        .iter()
        .zip(values)
        .any(|(left, right)| (left - right).abs() > TOLERANCE * largest)
    {
        return Err(MolError::unsupported(
            "the table of a CustomCompoundBondForce is not smooth at its points",
        ));
    }
    Ok(table)
}
