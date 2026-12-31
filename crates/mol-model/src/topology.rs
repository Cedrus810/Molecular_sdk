//! Simulation topology: bonded terms, exclusions, constraints, and virtual sites.

use std::collections::{HashMap, HashSet};

use mol_core::{AtomId, Length, MolError, MolResult, Structure};
use serde::{Deserialize, Serialize};

macro_rules! term_id {
    ($name:ident) => {
        #[derive(
            Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
        )]
        #[repr(transparent)]
        pub struct $name(pub u32);

        impl $name {
            pub const fn from_index(index: usize) -> Option<Self> {
                if index > u32::MAX as usize {
                    None
                } else {
                    Some(Self(index as u32))
                }
            }

            pub const fn from_raw(raw: u32) -> Self {
                Self(raw)
            }

            pub const fn index(self) -> usize {
                self.0 as usize
            }

            pub const fn raw(self) -> u32 {
                self.0
            }
        }
    };
}

term_id!(BondTermId);
term_id!(AngleTermId);
term_id!(DihedralTermId);
term_id!(ExclusionId);
term_id!(ExceptionPairId);
term_id!(ConstraintId);
term_id!(VirtualSiteId);

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DihedralKind {
    Proper,
    Improper,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BondTerm {
    pub id: BondTermId,
    pub atoms: [AtomId; 2],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AngleTerm {
    pub id: AngleTermId,
    pub atoms: [AtomId; 3],
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DihedralTerm {
    pub id: DihedralTermId,
    pub atoms: [AtomId; 4],
    pub kind: DihedralKind,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Exclusion {
    pub id: ExclusionId,
    pub first: AtomId,
    pub second: AtomId,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ExceptionPair {
    pub id: ExceptionPairId,
    pub first: AtomId,
    pub second: AtomId,
    pub charge_scale: f64,
    pub lj_scale: f64,
    /// Explicit charge product overrides combination and `charge_scale` when present.
    pub charge_product_e2: Option<f64>,
    /// Explicit LJ parameters override combination and `lj_scale` when present.
    pub lj_sigma: Option<Length>,
    pub lj_epsilon_kj_per_mol: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Constraint {
    pub id: ConstraintId,
    pub atoms: [AtomId; 2],
    pub distance: Length,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VirtualSite {
    pub id: VirtualSiteId,
    pub atom: AtomId,
    pub parents: Vec<AtomId>,
    pub geometry: VirtualSiteGeometry,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum VirtualSiteGeometry {
    Linear {
        weights: Vec<f64>,
    },
    OutOfPlane {
        weights: [f64; 3],
        cross_coefficient: f64,
    },
    /// A fixed place in axes that move with the parents, as in the OpenMM
    /// `LocalCoordinatesSite`. The weights give an origin and two directions; the
    /// axes are x along the first, z along their cross product, and y = z × x.
    LocalFrame {
        origin: Vec<f64>,
        x: Vec<f64>,
        y: Vec<f64>,
        position_nm: [f64; 3],
    },
}

/// A site at a fixed distance from its first parent, as GROMACS defines them.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FixedDistanceSite {
    /// Along the line to the second parent (`2fd`).
    Line { distance_nm: f64 },
    /// Towards the point `fraction` of the way from the second to the third parent
    /// (`3fd`).
    Plane { fraction: f64, distance_nm: f64 },
    /// In the plane of the parents, at an angle from the second towards the third
    /// (`3fad`).
    Angle { angle_rad: f64, distance_nm: f64 },
}

/// OpenMM allows the same error in the sums of weights.
const WEIGHT_SUM_TOLERANCE: f64 = 1.0e-6;

impl VirtualSiteGeometry {
    pub fn from_fixed_distance(site: FixedDistanceSite) -> Self {
        let (x, y, position_nm) = match site {
            FixedDistanceSite::Line { distance_nm } => {
                (vec![-1.0, 1.0], vec![-1.0, 1.0], [distance_nm, 0.0, 0.0])
            }
            FixedDistanceSite::Plane {
                fraction,
                distance_nm,
            } => (
                vec![-1.0, 1.0 - fraction, fraction],
                vec![-1.0, 0.0, 1.0],
                [distance_nm, 0.0, 0.0],
            ),
            FixedDistanceSite::Angle {
                angle_rad,
                distance_nm,
            } => (
                vec![-1.0, 1.0, 0.0],
                vec![-1.0, 0.0, 1.0],
                [
                    distance_nm * angle_rad.cos(),
                    distance_nm * angle_rad.sin(),
                    0.0,
                ],
            ),
        };
        let mut origin = vec![0.0; x.len()];
        origin[0] = 1.0;
        Self::LocalFrame {
            origin,
            x,
            y,
            position_nm,
        }
    }

    /// The same site in the form GROMACS uses, if it has one.
    pub fn fixed_distance(&self) -> Option<FixedDistanceSite> {
        const TOLERANCE: f64 = 1.0e-12;
        let Self::LocalFrame {
            origin,
            x,
            y,
            position_nm: [along, across, above],
        } = self
        else {
            return None;
        };
        let zero = |value: f64| value.abs() <= TOLERANCE;
        if !zero(origin[0] - 1.0)
            || !origin[1..].iter().all(|weight| zero(*weight))
            || !zero(*above)
        {
            return None;
        }
        match (x.as_slice(), y.as_slice()) {
            ([_, second], _) if zero(*across) && !zero(*second) => Some(FixedDistanceSite::Line {
                distance_nm: along * second.signum(),
            }),
            ([_, second, third], _) if zero(*across) && !zero(second + third) => {
                Some(FixedDistanceSite::Plane {
                    fraction: third / (second + third),
                    distance_nm: along * (second + third).signum(),
                })
            }
            ([_, second, third], [_, _, side])
                if zero(*third) && !zero(*second) && !zero(*side) =>
            {
                let (along, across) = (along * second.signum(), across * side.signum());
                Some(FixedDistanceSite::Angle {
                    angle_rad: across.atan2(along),
                    distance_nm: along.hypot(across),
                })
            }
            _ => None,
        }
    }

    /// The equivalent weights when the parents keep the given distances: between
    /// the first and second, first and third, and second and third.
    fn rigid(&self, distances_nm: &[f64]) -> Option<Self> {
        let first = [0.0; 3];
        match *distances_nm {
            [length] if length > 0.0 => {
                let place = self.position(&[first, [length, 0.0, 0.0]]).ok()?;
                let weight = place[0] / length;
                Some(Self::Linear {
                    weights: vec![1.0 - weight, weight],
                })
            }
            [second, third, between] if second > 0.0 => {
                let along = (second * second + third * third - between * between) / (2.0 * second);
                let across = (third * third - along * along).sqrt();
                if across.is_nan() || across <= 1.0e-6 * second {
                    return None; // The parents lie on a line.
                }
                let place = self
                    .position(&[first, [second, 0.0, 0.0], [along, across, 0.0]])
                    .ok()?;
                let third_weight = place[1] / across;
                let second_weight = (place[0] - third_weight * along) / second;
                let weights = [
                    1.0 - second_weight - third_weight,
                    second_weight,
                    third_weight,
                ];
                Some(if place[2].abs() <= 1.0e-12 {
                    Self::Linear {
                        weights: weights.to_vec(),
                    }
                } else {
                    Self::OutOfPlane {
                        weights,
                        cross_coefficient: place[2] / (second * across),
                    }
                })
            }
            _ => None,
        }
    }

    pub fn parent_count(&self) -> usize {
        match self {
            Self::Linear { weights } => weights.len(),
            Self::OutOfPlane { .. } => 3,
            Self::LocalFrame { origin, .. } => origin.len(),
        }
    }

    pub fn validate(&self) -> MolResult<()> {
        match self {
            Self::Linear { weights } => {
                if weights.is_empty() {
                    return Err(MolError::invalid(
                        "a linear virtual site requires at least one weight",
                    ));
                }
                if weights.iter().any(|weight| !weight.is_finite()) {
                    return Err(MolError::invalid(
                        "linear virtual-site weights must be finite",
                    ));
                }
            }
            Self::OutOfPlane {
                weights,
                cross_coefficient,
            } => {
                if weights.iter().any(|weight| !weight.is_finite())
                    || !cross_coefficient.is_finite()
                {
                    return Err(MolError::invalid(
                        "out-of-plane virtual-site parameters must be finite",
                    ));
                }
            }
            Self::LocalFrame {
                origin,
                x,
                y,
                position_nm,
            } => {
                if origin.len() < 2 || x.len() != origin.len() || y.len() != origin.len() {
                    return Err(MolError::invalid(
                        "a local-frame virtual site needs three weights for each of two or more parents",
                    ));
                }
                let sums = |weights: &[f64], expected: f64| {
                    (weights.iter().sum::<f64>() - expected).abs() <= WEIGHT_SUM_TOLERANCE
                };
                if !sums(origin, 1.0)
                    || !sums(x, 0.0)
                    || !sums(y, 0.0)
                    || position_nm.iter().any(|value| !value.is_finite())
                {
                    return Err(MolError::invalid(
                        "local-frame weights must add up to one for the origin and to zero for the directions",
                    ));
                }
            }
        }
        Ok(())
    }

    pub fn position(&self, parents: &[[f64; 3]]) -> MolResult<[f64; 3]> {
        self.validate()?;
        if parents.len() != self.parent_count() {
            return Err(MolError::invalid(
                "virtual-site parent position count does not match its geometry",
            ));
        }
        match self {
            Self::Linear { weights } => {
                let mut position = [0.0; 3];
                for (weight, parent) in weights.iter().zip(parents) {
                    for axis in 0..3 {
                        position[axis] += weight * parent[axis];
                    }
                }
                Ok(position)
            }
            Self::OutOfPlane {
                weights,
                cross_coefficient,
            } => {
                let first = parents[0];
                let second = parents[1];
                let third = parents[2];
                let v12 = sub(second, first);
                let v13 = sub(third, first);
                let cross = cross(v12, v13);
                Ok(std::array::from_fn(|axis| {
                    weights[0] * first[axis]
                        + weights[1] * second[axis]
                        + weights[2] * third[axis]
                        + cross_coefficient * cross[axis]
                }))
            }
            Self::LocalFrame {
                origin,
                x,
                y,
                position_nm: [along, across, above],
            } => {
                let axes = Axes::new(weighted(x, parents), weighted(y, parents))?;
                axes.require_plane(*across, *above)?;
                let [x_axis, y_axis, z_axis] = [axes.x, axes.y(), axes.z];
                let origin = weighted(origin, parents);
                Ok(std::array::from_fn(|axis| {
                    origin[axis]
                        + along * x_axis[axis]
                        + across * y_axis[axis]
                        + above * z_axis[axis]
                }))
            }
        }
    }

    pub fn distribute_force(
        &self,
        parents: &[[f64; 3]],
        force: [f64; 3],
    ) -> MolResult<Vec<[f64; 3]>> {
        self.validate()?;
        if parents.len() != self.parent_count() {
            return Err(MolError::invalid(
                "virtual-site parent position count does not match its geometry",
            ));
        }
        match self {
            Self::Linear { weights } => Ok(weights
                .iter()
                .map(|weight| std::array::from_fn(|axis| weight * force[axis]))
                .collect()),
            Self::OutOfPlane {
                weights,
                cross_coefficient,
            } => {
                let first = parents[0];
                let second = parents[1];
                let third = parents[2];
                let v12 = sub(second, first);
                let v13 = sub(third, first);
                let second_force = add(
                    scale(weights[1], force),
                    scale(*cross_coefficient, cross(v13, force)),
                );
                let third_force = add(
                    scale(weights[2], force),
                    scale(*cross_coefficient, cross(force, v12)),
                );
                let first_force = sub(force, add(second_force, third_force));
                Ok(vec![first_force, second_force, third_force])
            }
            Self::LocalFrame {
                origin,
                x,
                y,
                position_nm: [along, across, above],
            } => {
                let axes = Axes::new(weighted(x, parents), weighted(y, parents))?;
                axes.require_plane(*across, *above)?;
                let (on_x, on_y) = axes.direction_forces([*along, *across, *above], force);
                Ok((0..parents.len())
                    .map(|parent| {
                        add(
                            scale(origin[parent], force),
                            add(scale(x[parent], on_x), scale(y[parent], on_y)),
                        )
                    })
                    .collect())
            }
        }
    }
}

fn weighted(weights: &[f64], parents: &[[f64; 3]]) -> [f64; 3] {
    weights
        .iter()
        .zip(parents)
        .fold([0.0; 3], |sum, (weight, parent)| {
            add(sum, scale(*weight, *parent))
        })
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

/// Orthonormal axes built from two directions.
struct Axes {
    raw_x: [f64; 3],
    raw_y: [f64; 3],
    x_length: f64,
    /// Length of the cross product of the directions; zero when they are parallel.
    normal_length: f64,
    x: [f64; 3],
    z: [f64; 3],
}

impl Axes {
    fn new(raw_x: [f64; 3], raw_y: [f64; 3]) -> MolResult<Self> {
        let x_length = dot(raw_x, raw_x).sqrt();
        if x_length == 0.0 || !x_length.is_finite() {
            return Err(MolError::invalid(
                "the parents of a local-frame virtual site coincide",
            ));
        }
        let normal = cross(raw_x, raw_y);
        let mut normal_length = dot(normal, normal).sqrt();
        // Rounding leaves a tiny normal when the directions are parallel.
        if normal_length <= 1.0e-10 * x_length * dot(raw_y, raw_y).sqrt() {
            normal_length = 0.0;
        }
        Ok(Self {
            raw_x,
            raw_y,
            x_length,
            normal_length,
            x: scale(1.0 / x_length, raw_x),
            z: if normal_length > 0.0 {
                scale(1.0 / normal_length, normal)
            } else {
                [0.0; 3]
            },
        })
    }

    fn y(&self) -> [f64; 3] {
        cross(self.z, self.x)
    }

    fn require_plane(&self, across: f64, above: f64) -> MolResult<()> {
        if self.normal_length == 0.0 && (across != 0.0 || above != 0.0) {
            return Err(MolError::invalid(
                "the parents of a local-frame virtual site lie on a line",
            ));
        }
        Ok(())
    }

    /// Derivatives of `force · position` with respect to the two directions.
    fn direction_forces(
        &self,
        [along, across, above]: [f64; 3],
        force: [f64; 3],
    ) -> ([f64; 3], [f64; 3]) {
        // The part of a vector across x, divided by the length of x: how the unit
        // vector changes with the direction.
        let turn = |vector: [f64; 3]| {
            scale(
                1.0 / self.x_length,
                sub(vector, scale(dot(vector, self.x), self.x)),
            )
        };
        let from_x = turn(add(
            scale(along, force),
            scale(across, cross(force, self.z)),
        ));
        if self.normal_length == 0.0 {
            return (from_x, [0.0; 3]);
        }
        let on_z = add(scale(above, force), scale(across, cross(self.x, force)));
        let from_normal = scale(
            1.0 / self.normal_length,
            sub(on_z, scale(dot(on_z, self.z), self.z)),
        );
        (
            add(from_x, cross(self.raw_y, from_normal)),
            cross(from_normal, self.raw_x),
        )
    }
}

fn sub(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| first[axis] - second[axis])
}

fn add(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| first[axis] + second[axis])
}

fn scale(scale: f64, value: [f64; 3]) -> [f64; 3] {
    value.map(|component| scale * component)
}

fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Topology {
    pub bonds: Vec<BondTerm>,
    pub angles: Vec<AngleTerm>,
    pub dihedrals: Vec<DihedralTerm>,
    pub exclusions: Vec<Exclusion>,
    pub exceptions: Vec<ExceptionPair>,
    pub constraints: Vec<Constraint>,
    pub virtual_sites: Vec<VirtualSite>,
}

impl Topology {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_bond(&mut self, first: AtomId, second: AtomId) -> MolResult<BondTermId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.bonds
                .iter()
                .any(|term| pair_key(term.atoms[0], term.atoms[1]) == key)
        };
        self.push_bond(first, second, duplicate)
    }

    fn push_bond(
        &mut self,
        first: AtomId,
        second: AtomId,
        duplicate: bool,
    ) -> MolResult<BondTermId> {
        if first == second {
            return Err(MolError::invalid("a bond term requires two distinct atoms"));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate bond term"));
        }
        let id = BondTermId::from_index(self.bonds.len())
            .ok_or_else(|| MolError::invalid("too many bond terms"))?;
        self.bonds.push(BondTerm {
            id,
            atoms: [first, second],
        });
        Ok(id)
    }

    pub fn add_angle(&mut self, atoms: [AtomId; 3]) -> MolResult<AngleTermId> {
        let duplicate = {
            let key = angle_key(atoms);
            self.angles.iter().any(|term| angle_key(term.atoms) == key)
        };
        self.push_angle(atoms, duplicate)
    }

    fn push_angle(&mut self, atoms: [AtomId; 3], duplicate: bool) -> MolResult<AngleTermId> {
        if atoms[0] == atoms[1] || atoms[1] == atoms[2] || atoms[0] == atoms[2] {
            return Err(MolError::invalid(
                "an angle term requires three distinct atoms",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate angle term"));
        }
        let id = AngleTermId::from_index(self.angles.len())
            .ok_or_else(|| MolError::invalid("too many angle terms"))?;
        self.angles.push(AngleTerm { id, atoms });
        Ok(id)
    }

    pub fn add_dihedral(
        &mut self,
        atoms: [AtomId; 4],
        kind: DihedralKind,
    ) -> MolResult<DihedralTermId> {
        let duplicate = {
            let key = dihedral_key(atoms, kind);
            self.dihedrals
                .iter()
                .any(|term| dihedral_key(term.atoms, term.kind) == key)
        };
        self.push_dihedral(atoms, kind, duplicate)
    }

    fn push_dihedral(
        &mut self,
        atoms: [AtomId; 4],
        kind: DihedralKind,
        duplicate: bool,
    ) -> MolResult<DihedralTermId> {
        if atoms.iter().copied().collect::<HashSet<_>>().len() != 4 {
            return Err(MolError::invalid(
                "a dihedral term requires four distinct atoms",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate dihedral term"));
        }
        let id = DihedralTermId::from_index(self.dihedrals.len())
            .ok_or_else(|| MolError::invalid("too many dihedral terms"))?;
        self.dihedrals.push(DihedralTerm { id, atoms, kind });
        Ok(id)
    }

    pub fn add_exclusion(&mut self, first: AtomId, second: AtomId) -> MolResult<ExclusionId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.exclusions
                .iter()
                .any(|term| pair_key(term.first, term.second) == key)
        };
        self.push_exclusion(first, second, duplicate)
    }

    fn push_exclusion(
        &mut self,
        first: AtomId,
        second: AtomId,
        duplicate: bool,
    ) -> MolResult<ExclusionId> {
        if first == second {
            return Err(MolError::invalid(
                "an exclusion requires two distinct atoms",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate exclusion"));
        }
        let id = ExclusionId::from_index(self.exclusions.len())
            .ok_or_else(|| MolError::invalid("too many exclusions"))?;
        self.exclusions.push(Exclusion { id, first, second });
        Ok(id)
    }

    pub fn add_exception(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
    ) -> MolResult<ExceptionPairId> {
        self.add_exception_with_lj(first, second, charge_scale, lj_scale, None, None)
    }

    pub fn add_exception_with_lj(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        self.add_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            None,
            lj_sigma,
            lj_epsilon_kj_per_mol,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_exception_with_parameters(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        charge_product_e2: Option<f64>,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.exceptions
                .iter()
                .any(|term| pair_key(term.first, term.second) == key)
        };
        self.push_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            charge_product_e2,
            lj_sigma,
            lj_epsilon_kj_per_mol,
            duplicate,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn push_exception_with_parameters(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        charge_product_e2: Option<f64>,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
        duplicate: bool,
    ) -> MolResult<ExceptionPairId> {
        if first == second {
            return Err(MolError::invalid(
                "an exception pair requires two distinct atoms",
            ));
        }
        if !charge_scale.is_finite() || !lj_scale.is_finite() {
            return Err(MolError::invalid("exception-pair scales must be finite"));
        }
        if charge_product_e2.is_some_and(|value| !value.is_finite()) {
            return Err(MolError::invalid(
                "exception-pair charge product must be finite",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate exception pair"));
        }
        let id = ExceptionPairId::from_index(self.exceptions.len())
            .ok_or_else(|| MolError::invalid("too many exception pairs"))?;
        if lj_sigma.is_some() != lj_epsilon_kj_per_mol.is_some() {
            return Err(MolError::invalid(
                "exception-pair LJ sigma and epsilon must be provided together",
            ));
        }
        if let Some(sigma) = lj_sigma {
            if !sigma.as_nm().is_finite() || sigma.as_nm() <= 0.0 {
                return Err(MolError::invalid(
                    "exception-pair LJ sigma must be positive and finite",
                ));
            }
        }
        if lj_epsilon_kj_per_mol.is_some_and(|epsilon| !epsilon.is_finite() || epsilon < 0.0) {
            return Err(MolError::invalid(
                "exception-pair LJ epsilon must be nonnegative and finite",
            ));
        }
        self.exceptions.push(ExceptionPair {
            id,
            first,
            second,
            charge_scale,
            lj_scale,
            charge_product_e2,
            lj_sigma,
            lj_epsilon_kj_per_mol,
        });
        Ok(id)
    }

    pub fn add_constraint(
        &mut self,
        first: AtomId,
        second: AtomId,
        distance: Length,
    ) -> MolResult<ConstraintId> {
        let duplicate = {
            let key = pair_key(first, second);
            self.constraints
                .iter()
                .any(|term| pair_key(term.atoms[0], term.atoms[1]) == key)
        };
        self.push_constraint(first, second, distance, duplicate)
    }

    fn push_constraint(
        &mut self,
        first: AtomId,
        second: AtomId,
        distance: Length,
        duplicate: bool,
    ) -> MolResult<ConstraintId> {
        if first == second {
            return Err(MolError::invalid(
                "a constraint requires two distinct atoms",
            ));
        }
        if !distance.as_nm().is_finite() || distance.as_nm() <= 0.0 {
            return Err(MolError::invalid(
                "constraint distance must be positive and finite",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate constraint"));
        }
        let id = ConstraintId::from_index(self.constraints.len())
            .ok_or_else(|| MolError::invalid("too many constraints"))?;
        self.constraints.push(Constraint {
            id,
            atoms: [first, second],
            distance,
        });
        Ok(id)
    }

    pub fn add_virtual_site(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
    ) -> MolResult<VirtualSiteId> {
        let weight = 1.0 / parents.len() as f64;
        let weights = vec![weight; parents.len()];
        self.add_virtual_site_with_geometry(atom, parents, VirtualSiteGeometry::Linear { weights })
    }

    pub fn add_virtual_site_with_geometry(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
        geometry: VirtualSiteGeometry,
    ) -> MolResult<VirtualSiteId> {
        let duplicate = self.virtual_sites.iter().any(|site| site.atom == atom);
        self.push_virtual_site(atom, parents, geometry, duplicate)
    }

    fn push_virtual_site(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
        geometry: VirtualSiteGeometry,
        duplicate: bool,
    ) -> MolResult<VirtualSiteId> {
        if parents.is_empty() {
            return Err(MolError::invalid(
                "a virtual site requires at least one parent",
            ));
        }
        if parents.contains(&atom) {
            return Err(MolError::invalid("a virtual site cannot be its own parent"));
        }
        let unique = parents.iter().copied().collect::<HashSet<_>>();
        if unique.len() != parents.len() {
            return Err(MolError::invalid("virtual-site parents must be unique"));
        }
        geometry.validate()?;
        if geometry.parent_count() != parents.len() {
            return Err(MolError::invalid(
                "virtual-site geometry and parent count disagree",
            ));
        }
        if duplicate {
            return Err(MolError::invalid("duplicate virtual-site atom"));
        }
        let id = VirtualSiteId::from_index(self.virtual_sites.len())
            .ok_or_else(|| MolError::invalid("too many virtual sites"))?;
        self.virtual_sites.push(VirtualSite {
            id,
            atom,
            parents,
            geometry,
        });
        Ok(id)
    }

    /// Replaces local-frame sites by plain weights where constraints hold all
    /// parents at fixed distances from each other, as in rigid water. Returns how
    /// many sites changed.
    pub fn simplify_rigid_virtual_sites(&mut self) -> usize {
        let lengths = self
            .constraints
            .iter()
            .map(|constraint| {
                let [first, second] = constraint.atoms;
                (
                    (first.min(second), first.max(second)),
                    constraint.distance.as_nm(),
                )
            })
            .collect::<HashMap<_, _>>();
        let mut changed = 0;
        for site in &mut self.virtual_sites {
            if !matches!(site.geometry, VirtualSiteGeometry::LocalFrame { .. }) {
                continue;
            }
            let pairs: &[(usize, usize)] = match site.parents.len() {
                2 => &[(0, 1)],
                3 => &[(0, 1), (0, 2), (1, 2)],
                _ => continue,
            };
            let distances = pairs
                .iter()
                .map(|(first, second)| {
                    let (first, second) = (site.parents[*first], site.parents[*second]);
                    lengths
                        .get(&(first.min(second), first.max(second)))
                        .copied()
                })
                .collect::<Option<Vec<_>>>();
            if let Some(geometry) = distances.and_then(|own| site.geometry.rigid(&own)) {
                site.geometry = geometry;
                changed += 1;
            }
        }
        changed
    }

    /// Reconstructs all virtual-site positions, including nested sites.
    pub fn reconstruct_virtual_sites(&self, positions: &mut [f64]) -> MolResult<()> {
        if !positions.len().is_multiple_of(3) {
            return Err(MolError::invalid(
                "virtual-site position array length must be a multiple of three",
            ));
        }
        let site_indexes = self
            .virtual_sites
            .iter()
            .enumerate()
            .map(|(index, site)| (site.atom, index))
            .collect::<HashMap<_, _>>();
        let mut states = vec![0_u8; self.virtual_sites.len()];
        for index in 0..self.virtual_sites.len() {
            reconstruct_site(self, index, &site_indexes, &mut states, positions)?;
        }
        Ok(())
    }

    /// Moves forces from virtual sites to their parents and zeroes site forces.
    pub fn propagate_virtual_site_forces(
        &self,
        positions: &[f64],
        forces: &mut [f64],
    ) -> MolResult<()> {
        if positions.len() != forces.len() || !positions.len().is_multiple_of(3) {
            return Err(MolError::invalid(
                "virtual-site position and force arrays must have equal three-component lengths",
            ));
        }
        let site_indexes = self
            .virtual_sites
            .iter()
            .enumerate()
            .map(|(index, site)| (site.atom, index))
            .collect::<HashMap<_, _>>();
        let mut states = vec![0_u8; self.virtual_sites.len()];
        let mut order = Vec::with_capacity(self.virtual_sites.len());
        for index in 0..self.virtual_sites.len() {
            visit_site_order(self, index, &site_indexes, &mut states, &mut order)?;
        }
        for index in order.into_iter().rev() {
            let site = &self.virtual_sites[index];
            let parents = site
                .parents
                .iter()
                .map(|parent| {
                    let offset = parent.index() * 3;
                    let values = positions.get(offset..offset + 3).ok_or_else(|| {
                        MolError::invalid("virtual-site parent is outside the position array")
                    })?;
                    Ok([values[0], values[1], values[2]])
                })
                .collect::<MolResult<Vec<_>>>()?;
            let offset = site.atom.index() * 3;
            let force = [forces[offset], forces[offset + 1], forces[offset + 2]];
            forces[offset..offset + 3].fill(0.0);
            for (contribution, parent) in site
                .geometry
                .distribute_force(&parents, force)?
                .into_iter()
                .zip(&site.parents)
            {
                let parent_offset = parent.index() * 3;
                for axis in 0..3 {
                    forces[parent_offset + axis] += contribution[axis];
                }
            }
        }
        Ok(())
    }
}

fn reconstruct_site(
    topology: &Topology,
    index: usize,
    site_indexes: &HashMap<AtomId, usize>,
    states: &mut [u8],
    positions: &mut [f64],
) -> MolResult<()> {
    match states[index] {
        1 => return Err(MolError::invalid("virtual-site parent dependency cycle")),
        2 => return Ok(()),
        _ => {}
    }
    states[index] = 1;
    let site = &topology.virtual_sites[index];
    for parent in &site.parents {
        if let Some(parent_index) = site_indexes.get(parent) {
            reconstruct_site(topology, *parent_index, site_indexes, states, positions)?;
        }
    }
    let parents = site
        .parents
        .iter()
        .map(|parent| {
            let offset = parent.index() * 3;
            let values = positions.get(offset..offset + 3).ok_or_else(|| {
                MolError::invalid("virtual-site parent is outside the position array")
            })?;
            Ok([values[0], values[1], values[2]])
        })
        .collect::<MolResult<Vec<_>>>()?;
    let position = site.geometry.position(&parents)?;
    let offset = site.atom.index() * 3;
    let target = positions
        .get_mut(offset..offset + 3)
        .ok_or_else(|| MolError::invalid("virtual-site atom is outside the position array"))?;
    target.copy_from_slice(&position);
    states[index] = 2;
    Ok(())
}

fn visit_site_order(
    topology: &Topology,
    index: usize,
    site_indexes: &HashMap<AtomId, usize>,
    states: &mut [u8],
    order: &mut Vec<usize>,
) -> MolResult<()> {
    match states[index] {
        1 => return Err(MolError::invalid("virtual-site parent dependency cycle")),
        2 => return Ok(()),
        _ => {}
    }
    states[index] = 1;
    let site = &topology.virtual_sites[index];
    for parent in &site.parents {
        if let Some(parent_index) = site_indexes.get(parent) {
            visit_site_order(topology, *parent_index, site_indexes, states, order)?;
        }
    }
    states[index] = 2;
    order.push(index);
    Ok(())
}

/// Builds a [`Topology`] with constant-time duplicate checks.
///
/// Use this for whole systems; the `add_*` methods of [`Topology`] scan every
/// existing term and suit small edits.
#[derive(Debug, Clone, Default)]
pub struct TopologyBuilder {
    topology: Topology,
    bonds: HashSet<(AtomId, AtomId)>,
    angles: HashSet<[AtomId; 3]>,
    dihedrals: HashSet<([AtomId; 4], DihedralKind)>,
    exclusions: HashSet<(AtomId, AtomId)>,
    exceptions: HashSet<(AtomId, AtomId)>,
    constraints: HashSet<(AtomId, AtomId)>,
    virtual_sites: HashSet<AtomId>,
}

impl std::ops::Deref for TopologyBuilder {
    type Target = Topology;

    fn deref(&self) -> &Topology {
        &self.topology
    }
}

impl TopologyBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn build(self) -> Topology {
        self.topology
    }

    pub fn add_bond(&mut self, first: AtomId, second: AtomId) -> MolResult<BondTermId> {
        let key = pair_key(first, second);
        let id = self
            .topology
            .push_bond(first, second, self.bonds.contains(&key))?;
        self.bonds.insert(key);
        Ok(id)
    }

    pub fn add_angle(&mut self, atoms: [AtomId; 3]) -> MolResult<AngleTermId> {
        let key = angle_key(atoms);
        let id = self
            .topology
            .push_angle(atoms, self.angles.contains(&key))?;
        self.angles.insert(key);
        Ok(id)
    }

    pub fn add_dihedral(
        &mut self,
        atoms: [AtomId; 4],
        kind: DihedralKind,
    ) -> MolResult<DihedralTermId> {
        let key = dihedral_key(atoms, kind);
        let id = self
            .topology
            .push_dihedral(atoms, kind, self.dihedrals.contains(&key))?;
        self.dihedrals.insert(key);
        Ok(id)
    }

    pub fn add_exclusion(&mut self, first: AtomId, second: AtomId) -> MolResult<ExclusionId> {
        let key = pair_key(first, second);
        let id = self
            .topology
            .push_exclusion(first, second, self.exclusions.contains(&key))?;
        self.exclusions.insert(key);
        Ok(id)
    }

    pub fn add_exception_with_lj(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        self.add_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            None,
            lj_sigma,
            lj_epsilon_kj_per_mol,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_exception_with_parameters(
        &mut self,
        first: AtomId,
        second: AtomId,
        charge_scale: f64,
        lj_scale: f64,
        charge_product_e2: Option<f64>,
        lj_sigma: Option<Length>,
        lj_epsilon_kj_per_mol: Option<f64>,
    ) -> MolResult<ExceptionPairId> {
        let key = pair_key(first, second);
        let id = self.topology.push_exception_with_parameters(
            first,
            second,
            charge_scale,
            lj_scale,
            charge_product_e2,
            lj_sigma,
            lj_epsilon_kj_per_mol,
            self.exceptions.contains(&key),
        )?;
        self.exceptions.insert(key);
        Ok(id)
    }

    pub fn add_constraint(
        &mut self,
        first: AtomId,
        second: AtomId,
        distance: Length,
    ) -> MolResult<ConstraintId> {
        let key = pair_key(first, second);
        let id = self.topology.push_constraint(
            first,
            second,
            distance,
            self.constraints.contains(&key),
        )?;
        self.constraints.insert(key);
        Ok(id)
    }

    pub fn add_virtual_site(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
    ) -> MolResult<VirtualSiteId> {
        let weight = 1.0 / parents.len() as f64;
        let weights = vec![weight; parents.len()];
        self.add_virtual_site_with_geometry(atom, parents, VirtualSiteGeometry::Linear { weights })
    }

    pub fn add_virtual_site_with_geometry(
        &mut self,
        atom: AtomId,
        parents: Vec<AtomId>,
        geometry: VirtualSiteGeometry,
    ) -> MolResult<VirtualSiteId> {
        let key = atom;
        let id = self.topology.push_virtual_site(
            atom,
            parents,
            geometry,
            self.virtual_sites.contains(&key),
        )?;
        self.virtual_sites.insert(key);
        Ok(id)
    }
}

fn pair_key(first: AtomId, second: AtomId) -> (AtomId, AtomId) {
    if first < second {
        (first, second)
    } else {
        (second, first)
    }
}

fn angle_key(atoms: [AtomId; 3]) -> [AtomId; 3] {
    let reversed = [atoms[2], atoms[1], atoms[0]];
    atoms.min(reversed)
}

fn dihedral_key(atoms: [AtomId; 4], kind: DihedralKind) -> ([AtomId; 4], DihedralKind) {
    let reversed = [atoms[3], atoms[2], atoms[1], atoms[0]];
    let canonical = if kind == DihedralKind::Proper {
        atoms.min(reversed)
    } else {
        atoms
    };
    (canonical, kind)
}

impl Topology {
    pub fn validate(&self, structure: &Structure) -> MolResult<()> {
        structure.validate()?;
        let mut bonds = HashSet::new();
        for (index, term) in self.bonds.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid("bond-term IDs must match vector indexes"));
            }
            require_atom(structure, term.atoms[0])?;
            require_atom(structure, term.atoms[1])?;
            if term.atoms[0] == term.atoms[1] {
                return Err(MolError::invalid("a bond term requires two distinct atoms"));
            }
            if !bonds.insert(pair_key(term.atoms[0], term.atoms[1])) {
                return Err(MolError::invalid("duplicate bond term"));
            }
        }

        let mut angles = HashSet::new();
        for (index, term) in self.angles.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "angle-term IDs must match vector indexes",
                ));
            }
            for atom in term.atoms {
                require_atom(structure, atom)?;
            }
            if term.atoms.iter().copied().collect::<HashSet<_>>().len() != 3 {
                return Err(MolError::invalid(
                    "an angle term requires three distinct atoms",
                ));
            }
            if !angles.insert(angle_key(term.atoms)) {
                return Err(MolError::invalid("duplicate angle term"));
            }
        }

        let mut dihedrals = HashSet::new();
        for (index, term) in self.dihedrals.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "dihedral-term IDs must match vector indexes",
                ));
            }
            for atom in term.atoms {
                require_atom(structure, atom)?;
            }
            if term.atoms.iter().copied().collect::<HashSet<_>>().len() != 4 {
                return Err(MolError::invalid(
                    "a dihedral term requires four distinct atoms",
                ));
            }
            if !dihedrals.insert(dihedral_key(term.atoms, term.kind)) {
                return Err(MolError::invalid("duplicate dihedral term"));
            }
        }

        let mut exclusions = HashSet::new();
        for (index, term) in self.exclusions.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid("exclusion IDs must match vector indexes"));
            }
            require_atom(structure, term.first)?;
            require_atom(structure, term.second)?;
            if term.first == term.second {
                return Err(MolError::invalid(
                    "an exclusion requires two distinct atoms",
                ));
            }
            if !exclusions.insert(pair_key(term.first, term.second)) {
                return Err(MolError::invalid("duplicate exclusion"));
            }
        }

        let mut exceptions = HashSet::new();
        for (index, term) in self.exceptions.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "exception-pair IDs must match vector indexes",
                ));
            }
            require_atom(structure, term.first)?;
            require_atom(structure, term.second)?;
            if term.first == term.second {
                return Err(MolError::invalid(
                    "an exception pair requires two distinct atoms",
                ));
            }
            if !term.charge_scale.is_finite() || !term.lj_scale.is_finite() {
                return Err(MolError::invalid("exception-pair scales must be finite"));
            }
            if term
                .charge_product_e2
                .is_some_and(|value| !value.is_finite())
            {
                return Err(MolError::invalid(
                    "exception-pair charge product must be finite",
                ));
            }
            if let Some(sigma) = term.lj_sigma {
                if !sigma.as_nm().is_finite() || sigma.as_nm() <= 0.0 {
                    return Err(MolError::invalid(
                        "exception-pair LJ sigma must be positive and finite",
                    ));
                }
            }
            if term
                .lj_epsilon_kj_per_mol
                .is_some_and(|epsilon| !epsilon.is_finite() || epsilon < 0.0)
            {
                return Err(MolError::invalid(
                    "exception-pair LJ epsilon must be nonnegative and finite",
                ));
            }
            if term.lj_sigma.is_some() != term.lj_epsilon_kj_per_mol.is_some() {
                return Err(MolError::invalid(
                    "exception-pair LJ sigma and epsilon must be provided together",
                ));
            }
            let key = pair_key(term.first, term.second);
            if !exceptions.insert(key) {
                return Err(MolError::invalid("duplicate exception pair"));
            }
            if exclusions.contains(&key) {
                return Err(MolError::invalid(
                    "a pair cannot be both excluded and excepted",
                ));
            }
        }

        let mut constraints = HashSet::new();
        for (index, term) in self.constraints.iter().enumerate() {
            if term.id.index() != index {
                return Err(MolError::invalid(
                    "constraint IDs must match vector indexes",
                ));
            }
            require_atom(structure, term.atoms[0])?;
            require_atom(structure, term.atoms[1])?;
            if term.atoms[0] == term.atoms[1] {
                return Err(MolError::invalid(
                    "a constraint requires two distinct atoms",
                ));
            }
            if !term.distance.as_nm().is_finite() || term.distance.as_nm() <= 0.0 {
                return Err(MolError::invalid(
                    "constraint distance must be positive and finite",
                ));
            }
            if !constraints.insert(pair_key(term.atoms[0], term.atoms[1])) {
                return Err(MolError::invalid("duplicate constraint"));
            }
        }

        let mut sites = HashMap::new();
        let mut site_atoms = HashSet::new();
        for (index, site) in self.virtual_sites.iter().enumerate() {
            if site.id.index() != index {
                return Err(MolError::invalid(
                    "virtual-site IDs must match vector indexes",
                ));
            }
            require_atom(structure, site.atom)?;
            if site.parents.is_empty() || site.parents.contains(&site.atom) {
                return Err(MolError::invalid("invalid virtual-site parent list"));
            }
            site.geometry.validate()?;
            if site.geometry.parent_count() != site.parents.len() {
                return Err(MolError::invalid(
                    "virtual-site geometry and parent count disagree",
                ));
            }
            let unique = site.parents.iter().copied().collect::<HashSet<_>>();
            if unique.len() != site.parents.len() {
                return Err(MolError::invalid("virtual-site parents must be unique"));
            }
            for parent in &site.parents {
                require_atom(structure, *parent)?;
            }
            if sites.insert(site.atom, site.parents.clone()).is_some() {
                return Err(MolError::invalid("duplicate virtual-site atom"));
            }
            site_atoms.insert(site.atom);
        }
        for (index, atom) in structure.atoms.iter().enumerate() {
            if let Some(mass) = atom.mass {
                let atom_id = AtomId::from_raw(index as u32);
                if site_atoms.contains(&atom_id) {
                    if mass.as_da() != 0.0 {
                        return Err(MolError::invalid("virtual-site atoms must have zero mass"));
                    }
                } else if mass.as_da() <= 0.0 {
                    return Err(MolError::invalid(
                        "non-virtual-site atom masses must be positive",
                    ));
                }
            }
        }
        let mut states = HashMap::new();
        for atom in sites.keys() {
            visit_virtual_site(*atom, &sites, &mut states)?;
        }
        Ok(())
    }
}

fn require_atom(structure: &Structure, atom: AtomId) -> MolResult<()> {
    if atom.index() < structure.atoms.len() {
        Ok(())
    } else {
        Err(MolError::invalid(
            "topology atom reference is out of bounds",
        ))
    }
}

fn visit_virtual_site(
    atom: AtomId,
    sites: &HashMap<AtomId, Vec<AtomId>>,
    states: &mut HashMap<AtomId, u8>,
) -> MolResult<()> {
    match states.get(&atom) {
        Some(1) => return Err(MolError::invalid("virtual-site parent dependency cycle")),
        Some(2) => return Ok(()),
        _ => {}
    }
    states.insert(atom, 1);
    if let Some(parents) = sites.get(&atom) {
        for parent in parents {
            if sites.contains_key(parent) {
                visit_virtual_site(*parent, sites, states)?;
            }
        }
    }
    states.insert(atom, 2);
    Ok(())
}
