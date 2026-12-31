//! Torsion potentials given as a table of energies and slopes.

use std::f64::consts::{PI, TAU};

use mol_core::{MolError, MolResult};
use serde::{Deserialize, Serialize};

/// Energies and slopes at equally spaced angles from -180 to 180 degrees, both ends
/// included. Between two angles the energy is the cubic polynomial that has the
/// energies and slopes of both, as in GROMACS.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TorsionTable {
    pub energies_kj_per_mol: Vec<f64>,
    /// `dE/dphi`; GROMACS files hold its negative, per degree.
    pub slopes_kj_per_mol_rad: Vec<f64>,
}

impl TorsionTable {
    pub fn new(energies_kj_per_mol: Vec<f64>, slopes_kj_per_mol_rad: Vec<f64>) -> MolResult<Self> {
        let table = Self {
            energies_kj_per_mol,
            slopes_kj_per_mol_rad,
        };
        table.validate()?;
        Ok(table)
    }

    pub fn validate(&self) -> MolResult<()> {
        let count = self.energies_kj_per_mol.len();
        if count < 2 || self.slopes_kj_per_mol_rad.len() != count {
            return Err(MolError::invalid(
                "a torsion table needs one energy and one slope for each of at least two angles",
            ));
        }
        if self
            .energies_kj_per_mol
            .iter()
            .chain(&self.slopes_kj_per_mol_rad)
            .any(|value| !value.is_finite())
        {
            return Err(MolError::invalid("torsion table values must be finite"));
        }
        Ok(())
    }

    /// Number of intervals, one less than the number of angles.
    pub fn intervals(&self) -> usize {
        self.energies_kj_per_mol.len() - 1
    }

    /// `[a, b, c, d]` of every angle: `a + b e + c e^2 + d e^3` for `e` from 0 to 1
    /// is the energy up to the next one. The last angle has no interval, so `c` and
    /// `d` are zero there.
    pub fn coefficients(&self) -> Vec<[f64; 4]> {
        let width = TAU / self.intervals() as f64;
        let (energies, slopes) = (&self.energies_kj_per_mol, &self.slopes_kj_per_mol_rad);
        (0..energies.len())
            .map(|index| {
                let slope = slopes[index] * width;
                let Some(next) = energies.get(index + 1) else {
                    return [energies[index], slope, 0.0, 0.0];
                };
                let step = next - energies[index];
                let next_slope = slopes[index + 1] * width;
                [
                    energies[index],
                    slope,
                    3.0 * step - next_slope - 2.0 * slope,
                    slope + next_slope - 2.0 * step,
                ]
            })
            .collect()
    }

    /// Energy in kJ/mol and `dE/dphi` in kJ/mol/rad at an angle from -pi to pi.
    pub fn evaluate(&self, angle_rad: f64) -> (f64, f64) {
        let width = TAU / self.intervals() as f64;
        let place = ((angle_rad + PI) / width).clamp(0.0, self.intervals() as f64);
        let index = place as usize;
        let e = place - index as f64;
        let (energy, slope) = (
            |at: usize| self.energies_kj_per_mol[at],
            |at: usize| self.slopes_kj_per_mol_rad[at] * width,
        );
        if index == self.intervals() {
            return (energy(index), slope(index) / width);
        }
        let step = energy(index + 1) - energy(index);
        let b = slope(index);
        let c = 3.0 * step - slope(index + 1) - 2.0 * b;
        let d = b + slope(index + 1) - 2.0 * step;
        (
            energy(index) + e * (b + e * (c + e * d)),
            (b + e * (2.0 * c + 3.0 * d * e)) / width,
        )
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn table() -> TorsionTable {
        TorsionTable::new(
            vec![1.0, -2.0, 0.5, 4.0, 1.0],
            vec![0.3, -1.0, 2.0, 0.0, 0.3],
        )
        .unwrap()
    }

    #[test]
    fn points_keep_their_values_and_the_curve_is_smooth() {
        let table = table();
        for index in 0..=4 {
            let angle = -PI + index as f64 * TAU / 4.0;
            let (energy, slope) = table.evaluate(angle);
            assert!((energy - table.energies_kj_per_mol[index]).abs() < 1.0e-12);
            assert!((slope - table.slopes_kj_per_mol_rad[index]).abs() < 1.0e-12);
        }
        for step in 1..200 {
            let angle = -PI + f64::from(step) * TAU / 200.0;
            let [low, high] = [-1.0e-6, 1.0e-6].map(|shift| table.evaluate(angle + shift).0);
            let slope = (high - low) / 2.0e-6;
            assert!((slope - table.evaluate(angle).1).abs() < 1.0e-5);
        }
    }

    #[test]
    fn coefficients_describe_the_same_curve() {
        let table = table();
        let coefficients = table.coefficients();
        assert_eq!(coefficients.len(), 5);
        for (index, [a, b, c, d]) in coefficients[..4].iter().enumerate() {
            for e in [0.0, 0.25, 0.9] {
                let angle = -PI + (index as f64 + e) * TAU / 4.0;
                let energy = a + e * (b + e * (c + e * d));
                assert!((energy - table.evaluate(angle).0).abs() < 1.0e-12);
            }
        }
        assert!(TorsionTable::new(vec![1.0], vec![0.0]).is_err());
        assert!(TorsionTable::new(vec![1.0, 2.0], vec![0.0]).is_err());
        assert!(TorsionTable::new(vec![1.0, f64::NAN], vec![0.0; 2]).is_err());
    }
}
