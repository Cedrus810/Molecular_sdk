//! Centers, RMSD, and optimal rigid superposition.

use mol_core::{AtomId, MolError, MolResult};
use serde::{Deserialize, Serialize};

/// Relative eigenvalue gap below which the best rotation is not unique.
///
/// Four orders of magnitude above the rounding error of the eigenvalue solver.
pub const DEGENERATE_ROTATION_GAP: f64 = 1.0e-12;

/// Unweighted center of the selected atoms, in nm.
pub fn center_of_geometry(positions: &[f64], atoms: &[AtomId]) -> MolResult<[f64; 3]> {
    weighted_center(positions, atoms, |_| Ok(1.0))
}

/// Mass-weighted center of the selected atoms, in nm.
///
/// `masses` holds one mass in Da per atom of the whole system. Massless atoms
/// such as virtual sites are allowed as long as the total mass is positive.
pub fn center_of_mass(positions: &[f64], masses: &[f64], atoms: &[AtomId]) -> MolResult<[f64; 3]> {
    weighted_center(positions, atoms, |atom| {
        masses
            .get(atom.index())
            .copied()
            .ok_or_else(|| MolError::invalid(format!("atom {atom} has no mass")))
    })
}

fn weighted_center(
    positions: &[f64],
    atoms: &[AtomId],
    weight: impl Fn(AtomId) -> MolResult<f64>,
) -> MolResult<[f64; 3]> {
    if atoms.is_empty() {
        return Err(MolError::invalid("the center of zero atoms is undefined"));
    }
    let mut sum = [0.0; 3];
    let mut total = 0.0;
    for atom in atoms {
        let offset = atom.index() * 3;
        let point = positions
            .get(offset..offset + 3)
            .ok_or_else(|| MolError::invalid("center atom is out of bounds"))?;
        let weight = weight(*atom)?;
        if !weight.is_finite() || weight < 0.0 {
            return Err(MolError::invalid("weights must be nonnegative and finite"));
        }
        total += weight;
        for axis in 0..3 {
            sum[axis] += weight * point[axis];
        }
    }
    if total == 0.0 {
        return Err(MolError::invalid(
            "the center is undefined because the total weight is zero",
        ));
    }
    Ok(sum.map(|value| value / total))
}

/// `x -> rotation * x + translation`, with column vectors and nm.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RigidTransform {
    pub rotation: [[f64; 3]; 3],
    pub translation: [f64; 3],
}

impl RigidTransform {
    pub const IDENTITY: Self = Self {
        rotation: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        translation: [0.0; 3],
    };

    /// Rotates a direction such as a velocity, force, or cell vector.
    pub fn rotate(&self, vector: [f64; 3]) -> [f64; 3] {
        self.rotation
            .map(|row| (0..3).map(|axis| row[axis] * vector[axis]).sum())
    }

    pub fn apply(&self, point: [f64; 3]) -> [f64; 3] {
        let rotated = self.rotate(point);
        [0, 1, 2].map(|axis| rotated[axis] + self.translation[axis])
    }

    pub fn apply_to_positions(&self, positions: &mut [f64]) -> MolResult<()> {
        for_each_point(positions, |point| self.apply(point))
    }

    pub fn rotate_vectors(&self, vectors: &mut [f64]) -> MolResult<()> {
        for_each_point(vectors, |vector| self.rotate(vector))
    }
}

fn for_each_point(values: &mut [f64], map: impl Fn([f64; 3]) -> [f64; 3]) -> MolResult<()> {
    if !values.len().is_multiple_of(3) {
        return Err(MolError::invalid(
            "coordinate array length must be a multiple of three",
        ));
    }
    for point in values.as_chunks_mut::<3>().0 {
        *point = map(*point);
    }
    Ok(())
}

/// Best rigid fit of one coordinate set onto another.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Superposition {
    pub transform: RigidTransform,
    /// Weighted RMSD after the fit, in nm.
    pub rmsd_nm: f64,
    /// Relative gap between the best and second-best rotation. Zero for a
    /// single point or collinear points, where the rotation is arbitrary.
    pub rotation_gap: f64,
}

impl Superposition {
    /// Whether the coordinates determine a single best rotation.
    pub fn is_unique(&self) -> bool {
        self.rotation_gap > DEGENERATE_ROTATION_GAP
    }
}

/// Finds the proper rotation and translation that best move `mobile` onto
/// `reference`, minimizing the weighted RMSD (the Kabsch problem).
///
/// The quaternion form is used, so the result is always a rotation and never a
/// reflection; mirror images keep a nonzero RMSD. `weights` defaults to one per
/// atom.
pub fn superpose(
    mobile: &[f64],
    reference: &[f64],
    weights: Option<&[f64]>,
) -> MolResult<Superposition> {
    let atoms = paired_atoms(mobile, reference, weights)?;
    let ones;
    let weights = match weights {
        Some(weights) => weights,
        None => {
            ones = vec![1.0; atoms.len()];
            &ones
        }
    };
    let mobile_center = center_of_mass(mobile, weights, &atoms)?;
    let reference_center = center_of_mass(reference, weights, &atoms)?;
    let mut covariance = [[0.0_f64; 3]; 3];
    let mut spread = 0.0;
    for (index, weight) in weights.iter().enumerate() {
        let from = [0, 1, 2].map(|axis| mobile[index * 3 + axis] - mobile_center[axis]);
        let to = [0, 1, 2].map(|axis| reference[index * 3 + axis] - reference_center[axis]);
        for row in 0..3 {
            for column in 0..3 {
                covariance[row][column] += weight * from[row] * to[column];
            }
            spread += 0.5 * weight * (from[row] * from[row] + to[row] * to[row]);
        }
    }
    let [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = covariance;
    let (values, vectors) = symmetric_eigen([
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, yy - xx - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, zz - xx - yy],
    ]);
    let mut order = [0, 1, 2, 3];
    order.sort_by(|left, right| values[*right].total_cmp(&values[*left]));
    let rotation_gap = if spread > 0.0 {
        (values[order[0]] - values[order[1]]) / spread
    } else {
        0.0
    };
    let rotation = quaternion_matrix([0, 1, 2, 3].map(|row: usize| vectors[row][order[0]]));
    let mut transform = RigidTransform {
        rotation,
        translation: [0.0; 3],
    };
    let rotated_center = transform.rotate(mobile_center);
    transform.translation = [0, 1, 2].map(|axis| reference_center[axis] - rotated_center[axis]);
    let mut fitted = mobile.to_vec();
    transform.apply_to_positions(&mut fitted)?;
    Ok(Superposition {
        transform,
        rmsd_nm: rmsd(&fitted, reference, Some(weights))?,
        rotation_gap,
    })
}

/// Weighted RMSD in nm without any fitting.
pub fn rmsd(first: &[f64], second: &[f64], weights: Option<&[f64]>) -> MolResult<f64> {
    paired_atoms(first, second, weights)?;
    let mut sum = 0.0;
    let mut total = 0.0;
    for (index, (left, right)) in first
        .as_chunks::<3>()
        .0
        .iter()
        .zip(second.as_chunks::<3>().0)
        .enumerate()
    {
        let weight = weights.map_or(1.0, |weights| weights[index]);
        total += weight;
        sum += weight
            * (0..3)
                .map(|axis| (left[axis] - right[axis]).powi(2))
                .sum::<f64>();
    }
    if total == 0.0 {
        return Err(MolError::invalid(
            "RMSD is undefined because the total weight is zero",
        ));
    }
    Ok((sum / total).sqrt())
}

fn paired_atoms(first: &[f64], second: &[f64], weights: Option<&[f64]>) -> MolResult<Vec<AtomId>> {
    if first.len() != second.len() || !first.len().is_multiple_of(3) || first.is_empty() {
        return Err(MolError::invalid(
            "comparison requires two nonempty coordinate arrays of equal length",
        ));
    }
    if first.iter().chain(second).any(|value| !value.is_finite()) {
        return Err(MolError::invalid("positions must all be finite"));
    }
    let count = first.len() / 3;
    if let Some(weights) = weights {
        if weights.len() != count {
            return Err(MolError::invalid("one weight per atom is required"));
        }
        if weights
            .iter()
            .any(|value| !value.is_finite() || *value < 0.0)
        {
            return Err(MolError::invalid("weights must be nonnegative and finite"));
        }
    }
    (0..count)
        .map(|index| {
            AtomId::from_index(index).ok_or_else(|| MolError::invalid("too many atoms to compare"))
        })
        .collect()
}

fn quaternion_matrix([w, x, y, z]: [f64; 4]) -> [[f64; 3]; 3] {
    [
        [
            w * w + x * x - y * y - z * z,
            2.0 * (x * y - w * z),
            2.0 * (x * z + w * y),
        ],
        [
            2.0 * (x * y + w * z),
            w * w - x * x + y * y - z * z,
            2.0 * (y * z - w * x),
        ],
        [
            2.0 * (x * z - w * y),
            2.0 * (y * z + w * x),
            w * w - x * x - y * y + z * z,
        ],
    ]
}

/// Jacobi eigenvalues and column eigenvectors of a symmetric 4x4 matrix.
fn symmetric_eigen(mut matrix: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut vectors = [[0.0; 4]; 4];
    for (index, row) in vectors.iter_mut().enumerate() {
        row[index] = 1.0;
    }
    // Convergence is quadratic; a 4x4 matrix needs fewer than ten sweeps.
    for _ in 0..50 {
        let mut rotated = false;
        for p in 0..3 {
            for q in p + 1..4 {
                let off = matrix[p][q];
                if off.abs() <= f64::EPSILON * (matrix[p][p] * matrix[q][q]).abs().sqrt()
                    || off == 0.0
                {
                    continue;
                }
                rotated = true;
                let theta = (matrix[q][q] - matrix[p][p]) / (2.0 * off);
                let tangent = theta.signum() / (theta.abs() + theta.hypot(1.0));
                let cosine = 1.0 / tangent.hypot(1.0);
                let sine = tangent * cosine;
                for row in &mut matrix {
                    let (left, right) = (row[p], row[q]);
                    row[p] = cosine * left - sine * right;
                    row[q] = sine * left + cosine * right;
                }
                for column in 0..4 {
                    let (upper, lower) = (matrix[p][column], matrix[q][column]);
                    matrix[p][column] = cosine * upper - sine * lower;
                    matrix[q][column] = sine * upper + cosine * lower;
                }
                matrix[p][q] = 0.0;
                matrix[q][p] = 0.0;
                for row in &mut vectors {
                    let (left, right) = (row[p], row[q]);
                    row[p] = cosine * left - sine * right;
                    row[q] = sine * left + cosine * right;
                }
            }
        }
        if !rotated {
            break;
        }
    }
    ([0, 1, 2, 3].map(|index| matrix[index][index]), vectors)
}
