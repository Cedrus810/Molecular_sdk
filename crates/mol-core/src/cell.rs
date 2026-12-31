//! Periodic cell types. Vectors are row vectors stored in nanometres.

use serde::{Deserialize, Serialize};

use crate::{Diagnostic, DiagnosticCode, MolError, MolResult};

pub const MAX_CELL_CONDITION_NUMBER: f64 = 1.0e12;

/// Maximum component-wise difference between copies of the same cell in nm.
///
/// GRO stores box vectors to 1e-5 nm and PDB stores lengths to 1e-4 nm, so
/// copies read from different files agree only to this level.
pub const CELL_MATCH_TOLERANCE_NM: f64 = 1.0e-4;

/// Maximum number of lattice images examined by [`Cell::minimum_image`].
pub const MAX_MINIMUM_IMAGE_CANDIDATES: usize = 1_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Periodicity {
    Periodic,
    NonPeriodic,
    Unknown,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Cell {
    pub vectors: [[f64; 3]; 3],
    pub periodicity: [Periodicity; 3],
}

impl Cell {
    pub fn new(vectors: [[f64; 3]; 3], periodicity: [Periodicity; 3]) -> MolResult<Self> {
        let cell = Self {
            vectors,
            periodicity,
        };
        cell.validate()?;
        Ok(cell)
    }

    pub fn orthogonal(lengths_nm: [f64; 3], periodicity: [Periodicity; 3]) -> MolResult<Self> {
        Self::new(
            [
                [lengths_nm[0], 0.0, 0.0],
                [0.0, lengths_nm[1], 0.0],
                [0.0, 0.0, lengths_nm[2]],
            ],
            periodicity,
        )
    }

    pub fn validate(&self) -> MolResult<()> {
        for (row_index, row) in self.vectors.iter().enumerate() {
            for (column_index, value) in row.iter().enumerate() {
                if !value.is_finite() {
                    return Err(MolError::invalid(format!(
                        "cell vector [{row_index}][{column_index}] must be finite"
                    )));
                }
            }
        }
        if self.determinant() == 0.0 {
            return Err(MolError::invalid("cell matrix is singular"));
        }
        Ok(())
    }

    pub fn determinant(&self) -> f64 {
        let [a, b, c] = self.vectors;
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    }

    pub fn inverse(&self) -> MolResult<Self> {
        self.validate()?;
        let determinant = self.determinant();
        let scale = self
            .vectors
            .iter()
            .flatten()
            .map(|value| value.abs())
            .fold(0.0_f64, f64::max);
        let tolerance = f64::EPSILON * 16.0 * scale.powi(3);
        if determinant.abs() <= tolerance {
            return Err(MolError::invalid("cell matrix is numerically singular"));
        }

        let [a, b, c] = self.vectors;
        let inverse = [
            [
                (b[1] * c[2] - b[2] * c[1]) / determinant,
                (a[2] * c[1] - a[1] * c[2]) / determinant,
                (a[1] * b[2] - a[2] * b[1]) / determinant,
            ],
            [
                (b[2] * c[0] - b[0] * c[2]) / determinant,
                (a[0] * c[2] - a[2] * c[0]) / determinant,
                (a[2] * b[0] - a[0] * b[2]) / determinant,
            ],
            [
                (b[0] * c[1] - b[1] * c[0]) / determinant,
                (a[1] * c[0] - a[0] * c[1]) / determinant,
                (a[0] * b[1] - a[1] * b[0]) / determinant,
            ],
        ];
        let condition = self.condition_number_estimate(inverse);
        if !condition.is_finite() || condition > MAX_CELL_CONDITION_NUMBER {
            return Err(MolError::invalid(format!(
                "cell condition number {condition:.3e} exceeds {MAX_CELL_CONDITION_NUMBER:.3e}"
            )));
        }
        Ok(Self {
            vectors: inverse,
            periodicity: self.periodicity,
        })
    }

    /// Converts a Cartesian row vector to fractional coordinates.
    pub fn fractional_coordinates(&self, position: [f64; 3]) -> MolResult<[f64; 3]> {
        validate_position(position)?;
        let inverse = self.inverse()?;
        let mut fractional = [0.0_f64; 3];
        for axis in 0..3 {
            fractional[axis] = position
                .iter()
                .enumerate()
                .map(|(row, value)| value * inverse.vectors[row][axis])
                .sum();
        }
        if fractional.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("fractional coordinates are not finite"));
        }
        Ok(fractional)
    }

    /// Converts fractional coordinates to a Cartesian row vector.
    pub fn cartesian_coordinates(&self, fractional: [f64; 3]) -> MolResult<[f64; 3]> {
        validate_position(fractional)?;
        self.validate()?;
        let mut position = [0.0_f64; 3];
        for axis in 0..3 {
            position[axis] = fractional
                .iter()
                .enumerate()
                .map(|(row, value)| value * self.vectors[row][axis])
                .sum();
        }
        if position.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("Cartesian coordinates are not finite"));
        }
        Ok(position)
    }

    /// Wraps periodic fractional components into `[0, 1)`.
    ///
    /// Non-periodic components are preserved. Unknown periodicity is rejected
    /// because wrapping would require guessing the boundary condition.
    pub fn wrap_position(&self, position: [f64; 3]) -> MolResult<[f64; 3]> {
        let mut fractional = self.fractional_coordinates(position)?;
        for axis in 0..3 {
            match self.periodicity[axis] {
                Periodicity::Periodic => fractional[axis] -= fractional[axis].floor(),
                Periodicity::NonPeriodic => {}
                Periodicity::Unknown => {
                    return Err(MolError::unsupported(
                        "cannot wrap a cell with unknown periodicity",
                    ))
                }
            }
        }
        self.cartesian_coordinates(fractional)
    }

    /// Returns the shortest lattice-image displacement under this cell's
    /// periodic boundary conditions.
    ///
    /// The search uses reciprocal-vector norm bounds and is exact for the
    /// examined image set. It rejects cells whose bounded search would exceed
    /// [`MAX_MINIMUM_IMAGE_CANDIDATES`]. Non-periodic components are preserved;
    /// unknown periodicity is rejected.
    pub fn minimum_image(&self, displacement: [f64; 3]) -> MolResult<[f64; 3]> {
        validate_position(displacement)?;
        MinimumImage::new(self)?.apply(displacement)
    }

    /// Returns the minimum-image displacement from `first` to `second`.
    pub fn minimum_image_between(&self, first: [f64; 3], second: [f64; 3]) -> MolResult<[f64; 3]> {
        validate_position(first)?;
        validate_position(second)?;
        self.minimum_image(subtract(second, first))
    }

    /// Returns the minimum-image distance between two positions.
    pub fn minimum_image_distance(&self, first: [f64; 3], second: [f64; 3]) -> MolResult<f64> {
        let displacement = self.minimum_image_between(first, second)?;
        Ok(norm(displacement))
    }

    fn condition_number_estimate(&self, inverse: [[f64; 3]; 3]) -> f64 {
        let norm = |matrix: [[f64; 3]; 3]| {
            matrix
                .iter()
                .map(|row| row.iter().map(|value| value.abs()).sum::<f64>())
                .fold(0.0_f64, f64::max)
        };
        norm(self.vectors) * norm(inverse)
    }

    pub fn to_diagnostic(&self, message: impl Into<String>) -> Diagnostic {
        Diagnostic::error(DiagnosticCode::DegenerateCell, message).with_field("cell")
    }
}

/// [`Cell::minimum_image`] for many displacements in one cell: the cell is
/// checked and inverted once.
#[derive(Debug, Clone, Copy)]
pub struct MinimumImage {
    vectors: [[f64; 3]; 3],
    periodic: [bool; 3],
    /// `None` when no axis is periodic and displacements stay unchanged.
    lattice: Option<Lattice>,
}

#[derive(Debug, Clone, Copy)]
struct Lattice {
    inverse: [[f64; 3]; 3],
    /// Norms of the reciprocal vectors.
    reciprocal: [f64; 3],
    /// No lattice vector along the periodic axes is shorter than this.
    shortest: f64,
}

impl MinimumImage {
    pub fn new(cell: &Cell) -> MolResult<Self> {
        if cell.periodicity.contains(&Periodicity::Unknown) {
            return Err(MolError::unsupported(
                "cannot compute a minimum image with unknown periodicity",
            ));
        }
        let periodic = cell.periodicity.map(|axis| axis == Periodicity::Periodic);
        let lattice = if periodic.contains(&true) {
            let inverse = cell.inverse()?.vectors;
            let reciprocal = [0, 1, 2].map(|axis| {
                (0..3)
                    .map(|row| inverse[row][axis].powi(2))
                    .sum::<f64>()
                    .sqrt()
            });
            // A lattice vector crosses at least one whole layer of some axis.
            let shortest = (0..3)
                .filter(|axis| periodic[*axis])
                .map(|axis| reciprocal[axis].recip())
                .fold(f64::INFINITY, f64::min);
            Some(Lattice {
                inverse,
                reciprocal,
                shortest,
            })
        } else {
            None
        };
        Ok(Self {
            vectors: cell.vectors,
            periodic,
            lattice,
        })
    }

    /// Same result as [`Cell::minimum_image`].
    pub fn apply(&self, displacement: [f64; 3]) -> MolResult<[f64; 3]> {
        validate_position(displacement)?;
        let Some(lattice) = &self.lattice else {
            return Ok(displacement);
        };
        let mut fractional = [0.0_f64; 3];
        for (axis, component) in fractional.iter_mut().enumerate() {
            *component = displacement[0] * lattice.inverse[0][axis]
                + displacement[1] * lattice.inverse[1][axis]
                + displacement[2] * lattice.inverse[2][axis];
        }
        if fractional.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("fractional coordinates are not finite"));
        }
        let mut base = [0.0_f64; 3];
        for axis in 0..3 {
            if self.periodic[axis] {
                base[axis] = fractional[axis].round();
            }
        }
        let shift: [f64; 3] = std::array::from_fn(|component| {
            base[0] * self.vectors[0][component]
                + base[1] * self.vectors[1][component]
                + base[2] * self.vectors[2][component]
        });
        if shift.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("Cartesian coordinates are not finite"));
        }
        let initial = subtract(displacement, shift);
        let initial_norm = norm(initial);
        // Every other image is at least `shortest - initial_norm` long. When
        // that is longer by more than the tie tolerance, no search is needed.
        if lattice.shortest * (lattice.shortest - 2.0 * initial_norm)
            > 2.0 * tie_tolerance(initial_norm * initial_norm)
        {
            return Ok(initial);
        }
        let mut ranges = [(0_i64, 0_i64); 3];
        let mut candidate_count = 1_u128;
        for axis in 0..3 {
            if !self.periodic[axis] {
                continue;
            }
            let bound = initial_norm * lattice.reciprocal[axis];
            if !bound.is_finite() {
                return Err(MolError::invalid(
                    "minimum-image search bound is not finite",
                ));
            }
            let delta = fractional[axis] - base[axis];
            let epsilon = f64::EPSILON * 64.0 * (1.0 + bound);
            let low = (delta - bound - epsilon).ceil();
            let high = (delta + bound + epsilon).floor();
            if !low.is_finite() || !high.is_finite() || low > high {
                return Err(MolError::invalid("minimum-image search range is invalid"));
            }
            let low = f64_to_i64(low).ok_or_else(|| {
                MolError::unsupported(
                    "minimum-image search range exceeds supported integer offsets",
                )
            })?;
            let high = f64_to_i64(high).ok_or_else(|| {
                MolError::unsupported(
                    "minimum-image search range exceeds supported integer offsets",
                )
            })?;
            ranges[axis] = (low.min(0), high.max(0));
            let width = (ranges[axis].1 as i128 - ranges[axis].0 as i128 + 1) as u128;
            if width > MAX_MINIMUM_IMAGE_CANDIDATES as u128 {
                return Err(MolError::unsupported(format!(
                    "minimum-image search exceeds {MAX_MINIMUM_IMAGE_CANDIDATES} candidates"
                )));
            }
            candidate_count *= width;
            if candidate_count > MAX_MINIMUM_IMAGE_CANDIDATES as u128 {
                return Err(MolError::unsupported(format!(
                    "minimum-image search exceeds {MAX_MINIMUM_IMAGE_CANDIDATES} candidates"
                )));
            }
        }

        let mut best_offsets = [0_i64; 3];
        let mut best_squared = f64::INFINITY;
        for first in ranges[0].0..=ranges[0].1 {
            for second in ranges[1].0..=ranges[1].1 {
                for third in ranges[2].0..=ranges[2].1 {
                    let offsets = [first, second, third];
                    let residual = subtract(initial, lattice_combination(self.vectors, offsets));
                    let squared = residual.iter().map(|value| value * value).sum();
                    if better_candidate(squared, offsets, best_squared, best_offsets) {
                        best_squared = squared;
                        best_offsets = offsets;
                    }
                }
            }
        }
        Ok(subtract(
            initial,
            lattice_combination(self.vectors, best_offsets),
        ))
    }
}

fn validate_position(position: [f64; 3]) -> MolResult<()> {
    if position.iter().any(|value| !value.is_finite()) {
        return Err(MolError::invalid("position components must be finite"));
    }
    Ok(())
}

fn f64_to_i64(value: f64) -> Option<i64> {
    const TWO_POW_63: f64 = 9_223_372_036_854_775_808.0;
    if value.is_finite() && (-TWO_POW_63..TWO_POW_63).contains(&value) {
        Some(value as i64)
    } else {
        None
    }
}

fn subtract(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ]
}

fn norm(vector: [f64; 3]) -> f64 {
    vector.iter().map(|value| value * value).sum::<f64>().sqrt()
}

fn lattice_combination(vectors: [[f64; 3]; 3], offsets: [i64; 3]) -> [f64; 3] {
    let mut result = [0.0_f64; 3];
    for axis in 0..3 {
        let offset = offsets[axis] as f64;
        for component in 0..3 {
            result[component] += offset * vectors[axis][component];
        }
    }
    result
}

/// Squared lengths closer than this count as equal.
fn tie_tolerance(squared: f64) -> f64 {
    f64::EPSILON * 64.0 * squared.max(1.0)
}

fn better_candidate(
    squared: f64,
    offsets: [i64; 3],
    best_squared: f64,
    best_offsets: [i64; 3],
) -> bool {
    if !best_squared.is_finite() {
        return true;
    }
    let tolerance = tie_tolerance(best_squared);
    if squared < best_squared - tolerance {
        return true;
    }
    (squared - best_squared).abs() <= tolerance && offsets < best_offsets
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverts_orthogonal_and_triclinic_cells() {
        let orthogonal = Cell::orthogonal([2.0, 3.0, 4.0], [Periodicity::Periodic; 3]).unwrap();
        let inverse = orthogonal.inverse().unwrap();
        assert!((inverse.vectors[0][0] - 0.5).abs() < 1e-15);
        assert!((inverse.vectors[1][1] - 1.0 / 3.0).abs() < 1e-15);

        let triclinic = Cell::new(
            [[2.0, 0.0, 0.0], [0.5, 2.5, 0.0], [0.25, 0.75, 3.0]],
            [Periodicity::Periodic; 3],
        )
        .unwrap();
        let inverse = triclinic.inverse().unwrap();
        let inverse_transpose = [
            [
                inverse.vectors[0][0],
                inverse.vectors[1][0],
                inverse.vectors[2][0],
            ],
            [
                inverse.vectors[0][1],
                inverse.vectors[1][1],
                inverse.vectors[2][1],
            ],
            [
                inverse.vectors[0][2],
                inverse.vectors[1][2],
                inverse.vectors[2][2],
            ],
        ];
        for (row, row_vector) in triclinic.vectors.iter().enumerate() {
            for (column, inverse_column) in inverse_transpose.iter().enumerate() {
                let product: f64 = row_vector
                    .iter()
                    .zip(inverse_column.iter())
                    .map(|(left, right)| left * right)
                    .sum();
                let expected = if row == column { 1.0 } else { 0.0 };
                assert!((product - expected).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn rejects_degenerate_and_non_finite_cells() {
        assert!(Cell::new(
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            [Periodicity::Periodic; 3],
        )
        .is_err());
        assert!(Cell::orthogonal([f64::NAN, 1.0, 1.0], [Periodicity::Unknown; 3],).is_err());
    }

    #[test]
    fn distinguishes_unknown_periodicity() {
        let cell = Cell::orthogonal(
            [1.0, 1.0, 1.0],
            [
                Periodicity::Periodic,
                Periodicity::NonPeriodic,
                Periodicity::Unknown,
            ],
        )
        .unwrap();
        assert_eq!(cell.periodicity[2], Periodicity::Unknown);
    }

    #[test]
    fn converts_fractional_and_cartesian_coordinates() {
        let cell = Cell::new(
            [[2.0, 0.0, 0.0], [0.5, 2.5, 0.0], [0.25, 0.75, 3.0]],
            [Periodicity::Periodic; 3],
        )
        .unwrap();
        let fractional = [0.25, -0.5, 1.75];
        let cartesian = cell.cartesian_coordinates(fractional).unwrap();
        let round_trip = cell.fractional_coordinates(cartesian).unwrap();
        for (actual, expected) in round_trip.into_iter().zip(fractional) {
            assert!((actual - expected).abs() < 1.0e-12);
        }
    }

    #[test]
    fn wraps_only_periodic_directions_and_preserves_nonperiodic_components() {
        let cell = Cell::orthogonal(
            [2.0, 3.0, 4.0],
            [
                Periodicity::Periodic,
                Periodicity::NonPeriodic,
                Periodicity::Periodic,
            ],
        )
        .unwrap();
        let wrapped = cell.wrap_position([3.0, 5.0, 6.0]).unwrap();
        assert!((wrapped[0] - 1.0).abs() < 1.0e-12);
        assert!((wrapped[1] - 5.0).abs() < 1.0e-12);
        assert!((wrapped[2] - 2.0).abs() < 1.0e-12);

        let unknown = Cell::orthogonal(
            [2.0, 3.0, 4.0],
            [
                Periodicity::Periodic,
                Periodicity::NonPeriodic,
                Periodicity::Unknown,
            ],
        )
        .unwrap();
        assert!(unknown.wrap_position([0.0; 3]).is_err());
        assert!(unknown.minimum_image([0.0; 3]).is_err());
    }

    #[test]
    fn computes_orthogonal_minimum_images_and_half_box_ties() {
        let cell = Cell::orthogonal(
            [2.0, 3.0, 4.0],
            [
                Periodicity::Periodic,
                Periodicity::NonPeriodic,
                Periodicity::Periodic,
            ],
        )
        .unwrap();
        let image = cell.minimum_image([3.0, 5.0, 6.0]).unwrap();
        assert!((image[0].abs() - 1.0).abs() < 1.0e-12);
        assert!((image[1] - 5.0).abs() < 1.0e-12);
        assert!((image[2].abs() - 2.0).abs() < 1.0e-12);

        let periodic = Cell::orthogonal([2.0, 3.0, 4.0], [Periodicity::Periodic; 3]).unwrap();
        let half = periodic.minimum_image([1.0, 1.5, 2.0]).unwrap();
        assert_eq!(half.map(|value| value.abs()), [1.0, 1.5, 2.0]);
        assert!(
            (periodic.minimum_image_distance([0.0; 3], half).unwrap() - norm(half)).abs() < 1.0e-12
        );
    }

    #[test]
    fn minimum_image_is_invariant_under_integer_lattice_translations() {
        let cell = Cell::new(
            [[2.0, 0.0, 0.0], [0.5, 2.5, 0.0], [0.25, 0.75, 3.0]],
            [Periodicity::Periodic; 3],
        )
        .unwrap();
        let displacement = [0.37, -1.21, 2.34];
        let translated = [
            displacement[0] + 3.0 * cell.vectors[0][0] - 2.0 * cell.vectors[1][0]
                + cell.vectors[2][0],
            displacement[1] + 3.0 * cell.vectors[0][1] - 2.0 * cell.vectors[1][1]
                + cell.vectors[2][1],
            displacement[2] + 3.0 * cell.vectors[0][2] - 2.0 * cell.vectors[1][2]
                + cell.vectors[2][2],
        ];
        let first = cell.minimum_image(displacement).unwrap();
        let second = cell.minimum_image(translated).unwrap();
        for (actual, expected) in second.into_iter().zip(first) {
            assert!((actual - expected).abs() < 1.0e-12);
        }
    }

    #[test]
    fn triclinic_minimum_image_matches_independent_lattice_enumeration() {
        let cell = Cell::new(
            [[1.0, 0.0, 0.0], [1.8, 0.2, 0.0], [0.0, 0.0, 1.0]],
            [Periodicity::Periodic; 3],
        )
        .unwrap();
        for displacement in [[0.85, 0.1, 0.0], [-1.37, 0.43, 0.21], [2.2, -0.74, 1.3]] {
            let actual = cell.minimum_image(displacement).unwrap();
            let expected = brute_force_minimum_image(&cell, displacement, 12);
            assert!(
                (norm(actual) - norm(expected)).abs() < 1.0e-12,
                "displacement={displacement:?} actual={actual:?} expected={expected:?}"
            );
        }
    }

    #[test]
    fn rejects_non_finite_positions_degenerate_cells_and_excessive_searches() {
        let cell = Cell::orthogonal([2.0, 3.0, 4.0], [Periodicity::Periodic; 3]).unwrap();
        assert!(cell.fractional_coordinates([f64::NAN, 0.0, 0.0]).is_err());
        assert!(cell.minimum_image([f64::INFINITY, 0.0, 0.0]).is_err());

        let mut degenerate = cell;
        degenerate.vectors[0] = [0.0; 3];
        assert!(degenerate.fractional_coordinates([0.0; 3]).is_err());
        assert!(degenerate.minimum_image([0.0; 3]).is_err());

        let skewed = Cell::new(
            [[1.0, 0.0, 0.0], [60_000.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [Periodicity::Periodic; 3],
        )
        .unwrap();
        let error = skewed.minimum_image([0.0, 0.5, 0.0]).unwrap_err();
        assert!(matches!(error, MolError::Unsupported(_)), "{error:?}");
    }

    fn brute_force_minimum_image(cell: &Cell, displacement: [f64; 3], radius: i64) -> [f64; 3] {
        let mut best = [f64::INFINITY; 3];
        let mut best_squared = f64::INFINITY;
        for first in -radius..=radius {
            for second in -radius..=radius {
                for third in -radius..=radius {
                    let offsets = [first, second, third];
                    if offsets.iter().enumerate().any(|(axis, value)| {
                        cell.periodicity[axis] != Periodicity::Periodic && *value != 0
                    }) {
                        continue;
                    }
                    let lattice = lattice_combination(cell.vectors, offsets);
                    let residual = subtract(displacement, lattice);
                    let squared = residual.iter().map(|value| value * value).sum();
                    if squared < best_squared {
                        best_squared = squared;
                        best = residual;
                    }
                }
            }
        }
        best
    }
}
