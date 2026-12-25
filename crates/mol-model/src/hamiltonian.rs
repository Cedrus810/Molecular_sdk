//! Hamiltonian intermediate representation and reference evaluation.

use mol_core::{Angle, AtomId, Cell, Length, MolError, MolResult, Periodicity, Structure};
use serde::{Deserialize, Serialize};

use crate::pairwise::PairwiseNonbonded;
use crate::topology::DihedralKind;

const COULOMB_CONSTANT_KJ_NM_PER_MOL_E2: f64 = 138.935_457_644_076_5;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CombinationRule {
    LorentzBerthelot,
    Geometric,
    /// GROMACS combination rule 1: combine C6/C12 geometrically.
    C6C12Geometric,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BoundaryCondition {
    Unknown,
    NonPeriodic,
    Periodic,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LongRangeElectrostatics {
    Unknown,
    None,
    Cutoff,
    Pme,
    ReactionField,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ForceSwitch {
    #[default]
    None,
    Switch,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PotentialSwitch {
    #[default]
    None,
    Shift,
    Switch,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NonbondedRules {
    pub combination_rule: CombinationRule,
    pub charge_scale_12: f64,
    pub charge_scale_13: f64,
    pub charge_scale_14: f64,
    pub lj_scale_12: f64,
    pub lj_scale_13: f64,
    pub lj_scale_14: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimulationSettings {
    pub boundary: BoundaryCondition,
    pub long_range_electrostatics: LongRangeElectrostatics,
    pub cutoff: Option<Length>,
    #[serde(default)]
    pub force_switch: ForceSwitch,
    #[serde(default)]
    pub lj_potential_switch: PotentialSwitch,
    #[serde(default)]
    pub coulomb_potential_switch: PotentialSwitch,
    pub switch_distance: Option<Length>,
    /// Relative dielectric constant inside the cutoff. Zero means infinity.
    pub dielectric_constant: Option<f64>,
    /// Relative dielectric constant beyond the cutoff. Zero means infinity.
    #[serde(default)]
    pub reaction_field_dielectric_constant: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "function", rename_all = "snake_case")]
pub enum PotentialTerm {
    BondHarmonic {
        atoms: [AtomId; 2],
        /// kJ mol^-1 nm^-2
        force_constant_kj_per_mol_nm2: f64,
        equilibrium: Length,
        source: String,
    },
    AngleHarmonic {
        atoms: [AtomId; 3],
        /// kJ mol^-1 rad^-2
        force_constant_kj_per_mol_rad2: f64,
        equilibrium: Angle,
        source: String,
    },
    DihedralPeriodic {
        atoms: [AtomId; 4],
        kind: DihedralKind,
        /// kJ mol^-1
        force_constant_kj_per_mol: f64,
        periodicity: u32,
        phase: Angle,
        source: String,
    },
    NonbondedLj126 {
        atoms: [AtomId; 2],
        sigma: Length,
        /// kJ mol^-1
        epsilon_kj_per_mol: f64,
        source: String,
    },
    NonbondedCoulomb {
        atoms: [AtomId; 2],
        /// Product of the two charges in elementary-charge units.
        charge_product_e2: f64,
        source: String,
    },
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Hamiltonian {
    /// Bonded terms and explicit nonbonded pairs such as 1-4 exceptions.
    pub terms: Vec<PotentialTerm>,
    /// Interactions between all remaining pairs; `None` when there are none.
    #[serde(default)]
    pub pairwise: Option<PairwiseNonbonded>,
    pub nonbonded: NonbondedRules,
    pub settings: SimulationSettings,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReferenceEvaluation {
    pub energy_kj_per_mol: f64,
    pub forces_kj_per_mol_nm: Vec<f64>,
}

impl Hamiltonian {
    pub fn validate(&self, structure: &Structure) -> MolResult<()> {
        structure.validate()?;
        for term in &self.terms {
            for atom in term.atoms() {
                if atom.index() >= structure.atoms.len() {
                    return Err(MolError::invalid(
                        "Hamiltonian atom reference is out of bounds",
                    ));
                }
            }
            term.validate_parameters()?;
        }
        if let Some(pairwise) = &self.pairwise {
            pairwise.validate(structure.atoms.len())?;
        }
        let rules = &self.nonbonded;
        if ![
            rules.charge_scale_12,
            rules.charge_scale_13,
            rules.charge_scale_14,
            rules.lj_scale_12,
            rules.lj_scale_13,
            rules.lj_scale_14,
        ]
        .iter()
        .all(|value| value.is_finite())
        {
            return Err(MolError::invalid("nonbonded scales must be finite"));
        }
        if rules
            .combination_rule
            .eq(&CombinationRule::LorentzBerthelot)
            && rules.lj_scale_12 < 0.0
        {
            return Err(MolError::invalid("nonbonded scales must not be negative"));
        }
        if let Some(cutoff) = self.settings.cutoff {
            if !cutoff.as_nm().is_finite() || cutoff.as_nm() <= 0.0 {
                return Err(MolError::invalid("cutoff must be positive and finite"));
            }
        }
        let switching = self.settings.force_switch != ForceSwitch::None
            || self.settings.lj_potential_switch == PotentialSwitch::Switch
            || self.settings.coulomb_potential_switch == PotentialSwitch::Switch;
        if let Some(switch_distance) = self.settings.switch_distance {
            if !switch_distance.as_nm().is_finite() || switch_distance.as_nm() <= 0.0 {
                return Err(MolError::invalid(
                    "switch distance must be positive and finite",
                ));
            }
            if self
                .settings
                .cutoff
                .is_some_and(|cutoff| switch_distance.as_nm() >= cutoff.as_nm())
            {
                return Err(MolError::invalid(
                    "switch distance must be smaller than the cutoff",
                ));
            }
            if !switching {
                return Err(MolError::invalid(
                    "switch distance is present but switching is disabled",
                ));
            }
        } else if switching {
            return Err(MolError::invalid("switching requires a switch distance"));
        }
        for dielectric in [
            self.settings.dielectric_constant,
            self.settings.reaction_field_dielectric_constant,
        ]
        .into_iter()
        .flatten()
        {
            if !dielectric.is_finite() || dielectric < 0.0 {
                return Err(MolError::invalid(
                    "dielectric constants must be nonnegative and finite; zero means infinity",
                ));
            }
        }
        Ok(())
    }

    /// Evaluates the energy and analytic forces without a cell or cutoff.
    ///
    /// Positions are Cartesian nm in `[x0, y0, z0, x1, ...]` order. The
    /// returned force array uses the same order and kJ mol^-1 nm^-1 units.
    /// Pairwise interactions are summed over all pairs, so the cost is
    /// quadratic; run settings are not applied. Use
    /// [`Self::evaluate_reference_in_cell`] for a periodic cutoff.
    pub fn evaluate_reference(&self, positions: &[f64]) -> MolResult<ReferenceEvaluation> {
        let mut result = self.evaluate_terms(positions)?;
        if let Some(pairwise) = &self.pairwise {
            let plain = PairFunction {
                cutoff: f64::INFINITY,
                coulomb_scale: COULOMB_CONSTANT_KJ_NM_PER_MOL_E2,
                reaction_field: 0.0,
                coulomb_shift: 0.0,
                shift_lj: false,
            };
            result.add_pairwise(pairwise, positions, &plain, Ok)?;
        }
        Ok(result)
    }

    /// Evaluates the energy and forces with minimum images and the cutoff in
    /// `settings`.
    ///
    /// Supports plain-cutoff potential shifting and reaction-field
    /// electrostatics. Force switching and potential switching are unsupported.
    /// Explicit terms use the given coordinates directly, so molecules must be
    /// whole. GROMACS Verlet potential shifting also applies the Coulomb
    /// constant to true exclusions and self interactions.
    pub fn evaluate_reference_in_cell(
        &self,
        positions: &[f64],
        cell: &Cell,
    ) -> MolResult<ReferenceEvaluation> {
        let settings = &self.settings;
        let cutoff = settings
            .cutoff
            .ok_or_else(|| MolError::invalid("periodic evaluation requires a cutoff"))?
            .as_nm();
        if settings.boundary != BoundaryCondition::Periodic
            || settings.force_switch != ForceSwitch::None
            || settings.lj_potential_switch == PotentialSwitch::Switch
            || settings.coulomb_potential_switch == PotentialSwitch::Switch
        {
            return Err(MolError::unsupported(
                "periodic evaluation requires periodic boundaries and no switching",
            ));
        }
        let (epsilon_r, epsilon_rf) =
            match settings.long_range_electrostatics {
                LongRangeElectrostatics::Cutoff => (
                    dielectric_value(settings.dielectric_constant).unwrap_or(1.0),
                    f64::INFINITY,
                ),
                LongRangeElectrostatics::ReactionField => {
                    if settings.reaction_field_dielectric_constant.is_some() {
                        (
                            dielectric_value(settings.dielectric_constant).unwrap_or(1.0),
                            dielectric_value(settings.reaction_field_dielectric_constant)
                                .unwrap_or(f64::INFINITY),
                        )
                    } else {
                        (
                            1.0,
                            dielectric_value(settings.dielectric_constant).unwrap_or(f64::INFINITY),
                        )
                    }
                }
                _ => return Err(MolError::unsupported(
                    "periodic evaluation supports cutoff and reaction-field electrostatics only",
                )),
            };
        let coulomb_scale = if epsilon_r.is_infinite() {
            0.0
        } else {
            COULOMB_CONSTANT_KJ_NM_PER_MOL_E2 / epsilon_r
        };
        let (reaction_field, coulomb_shift) = match settings.long_range_electrostatics {
            LongRangeElectrostatics::Cutoff => (
                0.0,
                if settings.coulomb_potential_switch == PotentialSwitch::Shift {
                    1.0 / cutoff
                } else {
                    0.0
                },
            ),
            LongRangeElectrostatics::ReactionField => {
                if epsilon_r.is_infinite() {
                    (0.0, 0.0)
                } else {
                    let (linear, constant) = if epsilon_rf.is_infinite() {
                        (0.5 / cutoff.powi(3), 1.5 / cutoff)
                    } else {
                        let denominator = 2.0 * epsilon_rf + epsilon_r;
                        (
                            (epsilon_rf - epsilon_r) / denominator / cutoff.powi(3),
                            3.0 * epsilon_rf / denominator / cutoff,
                        )
                    };
                    (linear, constant)
                }
            }
            _ => unreachable!(),
        };
        let inverse = cell.inverse()?;
        for axis in 0..3 {
            let reciprocal = (0..3)
                .map(|row| inverse.vectors[row][axis].powi(2))
                .sum::<f64>()
                .sqrt();
            if cell.periodicity[axis] == Periodicity::Periodic && cutoff > 0.5 / reciprocal {
                return Err(MolError::invalid(
                    "cutoff must not exceed half the cell's perpendicular width",
                ));
            }
        }
        let mut result = self.evaluate_terms(positions)?;
        if let Some(pairwise) = &self.pairwise {
            let function = PairFunction {
                cutoff,
                coulomb_scale,
                reaction_field,
                coulomb_shift,
                shift_lj: settings.lj_potential_switch == PotentialSwitch::Shift,
            };
            let lengths = orthogonal_lengths(cell);
            result.add_pairwise(pairwise, positions, &function, |delta| match lengths {
                Some(lengths) => Ok([0, 1, 2].map(|axis| {
                    delta[axis] - lengths[axis] * (delta[axis] / lengths[axis]).round()
                })),
                None => cell.minimum_image(delta),
            })?;
            if settings.long_range_electrostatics == LongRangeElectrostatics::Cutoff
                && settings.coulomb_potential_switch == PotentialSwitch::Shift
            {
                result.add_gromacs_coulomb_shift_constant(pairwise, coulomb_scale / cutoff);
            }
        }
        Ok(result)
    }

    fn evaluate_terms(&self, positions: &[f64]) -> MolResult<ReferenceEvaluation> {
        if !positions.len().is_multiple_of(3) {
            return Err(MolError::invalid(
                "position array length must be a multiple of three",
            ));
        }
        if positions.iter().any(|value| !value.is_finite()) {
            return Err(MolError::invalid("positions must all be finite"));
        }
        let particle_count = positions.len() / 3;
        if let Some(pairwise) = &self.pairwise {
            pairwise.validate(particle_count)?;
        }
        let mut energy = 0.0_f64;
        let mut forces = vec![0.0_f64; positions.len()];
        for term in &self.terms {
            term.validate_parameters()?;
            if term
                .atoms()
                .iter()
                .any(|atom| atom.index() >= particle_count)
            {
                return Err(MolError::invalid(
                    "Hamiltonian atom reference is outside the position array",
                ));
            }
            energy += term.evaluate(positions, &mut forces)?;
        }
        Ok(ReferenceEvaluation {
            energy_kj_per_mol: energy,
            forces_kj_per_mol_nm: forces,
        })
    }
}

/// Pair potential `k q (1/r + reaction_field r^2 - shift)` plus LJ126, both cut
/// off without smoothing.
struct PairFunction {
    cutoff: f64,
    coulomb_scale: f64,
    reaction_field: f64,
    coulomb_shift: f64,
    shift_lj: bool,
}

impl ReferenceEvaluation {
    fn add_pairwise(
        &mut self,
        pairwise: &PairwiseNonbonded,
        positions: &[f64],
        function: &PairFunction,
        image: impl Fn([f64; 3]) -> MolResult<[f64; 3]>,
    ) -> MolResult<()> {
        let point = |atom: usize| [0, 1, 2].map(|axis| positions[atom * 3 + axis]);
        pairwise.for_each_pair(|first, second, charge_product, lj| {
            if charge_product == 0.0 && lj.epsilon_kj_per_mol == 0.0 {
                return Ok(());
            }
            let delta = image(sub(point(second), point(first)))?;
            let distance = norm(delta);
            if distance > function.cutoff {
                return Ok(());
            }
            if distance == 0.0 {
                return Err(MolError::invalid("nonbonded distance must be nonzero"));
            }
            let sr6 = (lj.sigma.as_nm() / distance).powi(6);
            let charge = function.coulomb_scale * charge_product;
            let lj_energy = 4.0 * lj.epsilon_kj_per_mol * (sr6 * sr6 - sr6);
            let lj_shift = if function.shift_lj {
                let cutoff_sr6 = (lj.sigma.as_nm() / function.cutoff).powi(6);
                4.0 * lj.epsilon_kj_per_mol * (cutoff_sr6 * cutoff_sr6 - cutoff_sr6)
            } else {
                0.0
            };
            self.energy_kj_per_mol += lj_energy - lj_shift
                + charge
                    * (1.0 / distance + function.reaction_field * distance * distance
                        - function.coulomb_shift);
            let derivative = 24.0 * lj.epsilon_kj_per_mol / distance * (sr6 - 2.0 * sr6 * sr6)
                + charge * (2.0 * function.reaction_field * distance - 1.0 / (distance * distance));
            for axis in 0..3 {
                let force = derivative * delta[axis] / distance;
                self.forces_kj_per_mol_nm[first * 3 + axis] += force;
                self.forces_kj_per_mol_nm[second * 3 + axis] -= force;
            }
            Ok(())
        })
    }

    fn add_gromacs_coulomb_shift_constant(&mut self, pairwise: &PairwiseNonbonded, scale: f64) {
        let mut charge_sum = pairwise
            .charges_e
            .iter()
            .map(|charge| 0.5 * charge * charge)
            .sum::<f64>();
        for [first, second] in &pairwise.excluded {
            charge_sum += pairwise.charges_e[first.index()] * pairwise.charges_e[second.index()];
        }
        self.energy_kj_per_mol -= scale * charge_sum;
    }
}

fn dielectric_value(value: Option<f64>) -> Option<f64> {
    value.map(|value| if value == 0.0 { f64::INFINITY } else { value })
}

/// Edge lengths when the cell is axis-aligned and periodic in all directions.
fn orthogonal_lengths(cell: &Cell) -> Option<[f64; 3]> {
    let diagonal =
        (0..3).all(|row| (0..3).all(|column| row == column || cell.vectors[row][column] == 0.0));
    (diagonal && cell.periodicity == [Periodicity::Periodic; 3])
        .then(|| [0, 1, 2].map(|axis| cell.vectors[axis][axis].abs()))
}

impl PotentialTerm {
    pub fn atoms(&self) -> &[AtomId] {
        match self {
            Self::BondHarmonic { atoms, .. }
            | Self::NonbondedLj126 { atoms, .. }
            | Self::NonbondedCoulomb { atoms, .. } => atoms,
            Self::AngleHarmonic { atoms, .. } => atoms,
            Self::DihedralPeriodic { atoms, .. } => atoms,
        }
    }

    fn validate_parameters(&self) -> MolResult<()> {
        match self {
            Self::BondHarmonic {
                force_constant_kj_per_mol_nm2,
                equilibrium,
                ..
            } => {
                if !force_constant_kj_per_mol_nm2.is_finite()
                    || !equilibrium.as_nm().is_finite()
                    || equilibrium.as_nm() <= 0.0
                {
                    return Err(MolError::invalid("invalid harmonic bond parameters"));
                }
            }
            Self::AngleHarmonic {
                force_constant_kj_per_mol_rad2,
                equilibrium,
                ..
            } => {
                if !force_constant_kj_per_mol_rad2.is_finite() || !equilibrium.as_rad().is_finite()
                {
                    return Err(MolError::invalid("invalid harmonic angle parameters"));
                }
            }
            Self::DihedralPeriodic {
                force_constant_kj_per_mol,
                periodicity,
                phase,
                ..
            } => {
                if !force_constant_kj_per_mol.is_finite()
                    || *periodicity == 0
                    || !phase.as_rad().is_finite()
                {
                    return Err(MolError::invalid("invalid periodic dihedral parameters"));
                }
            }
            Self::NonbondedLj126 {
                sigma,
                epsilon_kj_per_mol,
                ..
            } => {
                if !sigma.as_nm().is_finite()
                    || sigma.as_nm() <= 0.0
                    || !epsilon_kj_per_mol.is_finite()
                {
                    return Err(MolError::invalid("invalid Lennard-Jones parameters"));
                }
            }
            Self::NonbondedCoulomb {
                charge_product_e2, ..
            } => {
                if !charge_product_e2.is_finite() {
                    return Err(MolError::invalid("Coulomb charge product must be finite"));
                }
            }
        }
        Ok(())
    }

    fn evaluate(&self, positions: &[f64], forces: &mut [f64]) -> MolResult<f64> {
        match self {
            Self::BondHarmonic {
                atoms,
                force_constant_kj_per_mol_nm2,
                equilibrium,
                ..
            } => {
                let first = atom_position(positions, atoms[0]);
                let second = atom_position(positions, atoms[1]);
                let delta = sub(second, first);
                let distance = norm(delta);
                if distance == 0.0 {
                    return Err(MolError::invalid(
                        "harmonic bond distance must be nonzero for force evaluation",
                    ));
                }
                let extension = distance - equilibrium.as_nm();
                let derivative = force_constant_kj_per_mol_nm2 * extension;
                let direction = scale(delta, 1.0 / distance);
                add_force(forces, atoms[0], scale(direction, derivative));
                add_force(forces, atoms[1], scale(direction, -derivative));
                Ok(0.5 * force_constant_kj_per_mol_nm2 * extension * extension)
            }
            Self::AngleHarmonic {
                atoms,
                force_constant_kj_per_mol_rad2,
                equilibrium,
                ..
            } => {
                let first = atom_position(positions, atoms[0]);
                let center = atom_position(positions, atoms[1]);
                let last = atom_position(positions, atoms[2]);
                let left = sub(first, center);
                let right = sub(last, center);
                let left_norm = norm(left);
                let right_norm = norm(right);
                if left_norm == 0.0 || right_norm == 0.0 {
                    return Err(MolError::invalid(
                        "harmonic angle arms must have nonzero length",
                    ));
                }
                let cosine = dot(left, right) / (left_norm * right_norm);
                let cosine = cosine.clamp(-1.0, 1.0);
                let angle = cosine.acos();
                let sine = angle.sin();
                if sine.abs() <= f64::EPSILON {
                    return Err(MolError::invalid(
                        "harmonic angle is collinear; force evaluation is undefined",
                    ));
                }
                let derivative = force_constant_kj_per_mol_rad2 * (angle - equilibrium.as_rad());
                let gradient_left = scale(
                    sub(
                        scale(left, cosine / (left_norm * left_norm)),
                        scale(right, 1.0 / (left_norm * right_norm)),
                    ),
                    1.0 / sine,
                );
                let gradient_right = scale(
                    sub(
                        scale(right, cosine / (right_norm * right_norm)),
                        scale(left, 1.0 / (left_norm * right_norm)),
                    ),
                    1.0 / sine,
                );
                let force_first = scale(gradient_left, -derivative);
                let force_last = scale(gradient_right, -derivative);
                let force_center = scale(add(force_first, force_last), -1.0);
                add_force(forces, atoms[0], force_first);
                add_force(forces, atoms[1], force_center);
                add_force(forces, atoms[2], force_last);
                Ok(0.5 * force_constant_kj_per_mol_rad2 * (angle - equilibrium.as_rad()).powi(2))
            }
            Self::DihedralPeriodic {
                atoms,
                force_constant_kj_per_mol,
                periodicity,
                phase,
                ..
            } => {
                let first = atom_position(positions, atoms[0]);
                let second = atom_position(positions, atoms[1]);
                let third = atom_position(positions, atoms[2]);
                let fourth = atom_position(positions, atoms[3]);
                let b1 = sub(first, second);
                let b2 = sub(third, second);
                let b3 = sub(fourth, third);
                let b2_norm = norm(b2);
                let n1 = cross(b1, b2);
                let n2 = cross(b2, b3);
                let n1_squared = dot(n1, n1);
                let n2_squared = dot(n2, n2);
                if b2_norm == 0.0 || n1_squared == 0.0 || n2_squared == 0.0 {
                    return Err(MolError::invalid(
                        "dihedral geometry is degenerate for force evaluation",
                    ));
                }
                let x = dot(n1, n2);
                let y = dot(cross(n1, n2), scale(b2, 1.0 / b2_norm));
                // `b1` points from the second to the first atom, so `n1` is opposite to
                // the IUPAC plane normal; negate both components to give trans = pi.
                let phi = (-y).atan2(-x);
                let n = f64::from(*periodicity);
                let argument = n * phi - phase.as_rad();
                let derivative = -force_constant_kj_per_mol * n * argument.sin();
                let force_first = scale(n1, -derivative * b2_norm / n1_squared);
                let force_fourth = scale(n2, -derivative * b2_norm / n2_squared);
                let b2_squared = b2_norm * b2_norm;
                let dot1 = dot(b1, b2) / b2_squared;
                let dot2 = dot(b3, b2) / b2_squared;
                let force_second = add(scale(force_first, dot1 - 1.0), scale(force_fourth, dot2));
                let force_third = scale(add(add(force_first, force_second), force_fourth), -1.0);
                add_force(forces, atoms[0], force_first);
                add_force(forces, atoms[1], force_second);
                add_force(forces, atoms[2], force_third);
                add_force(forces, atoms[3], force_fourth);
                Ok(force_constant_kj_per_mol * (1.0 + argument.cos()))
            }
            Self::NonbondedLj126 {
                atoms,
                sigma,
                epsilon_kj_per_mol,
                ..
            } => {
                let first = atom_position(positions, atoms[0]);
                let second = atom_position(positions, atoms[1]);
                let delta = sub(second, first);
                let distance = norm(delta);
                if distance == 0.0 {
                    return Err(MolError::invalid("Lennard-Jones distance must be nonzero"));
                }
                let sr6 = (sigma.as_nm() / distance).powi(6);
                let sr12 = sr6 * sr6;
                let derivative = 24.0 * epsilon_kj_per_mol / distance * (sr6 - 2.0 * sr12);
                let direction = scale(delta, 1.0 / distance);
                add_force(forces, atoms[0], scale(direction, derivative));
                add_force(forces, atoms[1], scale(direction, -derivative));
                Ok(4.0 * epsilon_kj_per_mol * (sr12 - sr6))
            }
            Self::NonbondedCoulomb {
                atoms,
                charge_product_e2,
                ..
            } => {
                let first = atom_position(positions, atoms[0]);
                let second = atom_position(positions, atoms[1]);
                let delta = sub(second, first);
                let distance = norm(delta);
                if distance == 0.0 {
                    return Err(MolError::invalid("Coulomb distance must be nonzero"));
                }
                let derivative =
                    -COULOMB_CONSTANT_KJ_NM_PER_MOL_E2 * charge_product_e2 / (distance * distance);
                let direction = scale(delta, 1.0 / distance);
                add_force(forces, atoms[0], scale(direction, derivative));
                add_force(forces, atoms[1], scale(direction, -derivative));
                Ok(COULOMB_CONSTANT_KJ_NM_PER_MOL_E2 * charge_product_e2 / distance)
            }
        }
    }
}

fn atom_position(positions: &[f64], atom: AtomId) -> [f64; 3] {
    let offset = atom.index() * 3;
    [
        positions[offset],
        positions[offset + 1],
        positions[offset + 2],
    ]
}

fn add_force(forces: &mut [f64], atom: AtomId, force: [f64; 3]) {
    let offset = atom.index() * 3;
    forces[offset] += force[0];
    forces[offset + 1] += force[1];
    forces[offset + 2] += force[2];
}

fn add(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[0] + second[0],
        first[1] + second[1],
        first[2] + second[2],
    ]
}

fn sub(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ]
}

fn scale(vector: [f64; 3], factor: f64) -> [f64; 3] {
    [vector[0] * factor, vector[1] * factor, vector[2] * factor]
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

fn norm(vector: [f64; 3]) -> f64 {
    dot(vector, vector).sqrt()
}
