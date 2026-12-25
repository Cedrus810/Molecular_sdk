#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{Angle, AtomId, Length, NewAtom, Structure};
use mol_model::{
    BoundaryCondition, CombinationRule, DihedralKind, ForceSwitch, Hamiltonian,
    LongRangeElectrostatics, NonbondedRules, PotentialSwitch, PotentialTerm, SimulationSettings,
};

fn structure(atom_count: usize) -> Structure {
    let mut structure = Structure::new();
    for index in 0..atom_count {
        structure
            .add_atom(NewAtom::new(format!("A{index}")))
            .unwrap();
    }
    structure
}

fn atoms(count: usize) -> Vec<AtomId> {
    (0..count)
        .map(|index| AtomId::from_raw(u32::try_from(index).unwrap()))
        .collect()
}

fn nonbonded_rules() -> NonbondedRules {
    NonbondedRules {
        combination_rule: CombinationRule::LorentzBerthelot,
        charge_scale_12: 0.0,
        charge_scale_13: 0.0,
        charge_scale_14: 0.5,
        lj_scale_12: 0.0,
        lj_scale_13: 0.0,
        lj_scale_14: 0.5,
    }
}

fn settings() -> SimulationSettings {
    SimulationSettings {
        boundary: BoundaryCondition::NonPeriodic,
        long_range_electrostatics: LongRangeElectrostatics::None,
        cutoff: None,
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    }
}

fn hamiltonian(term: PotentialTerm) -> Hamiltonian {
    Hamiltonian {
        terms: vec![term],
        pairwise: None,
        nonbonded: nonbonded_rules(),
        settings: settings(),
    }
}

fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "actual {actual:.16}, expected {expected:.16}, difference {:.16}",
        (actual - expected).abs()
    );
}

fn finite_difference_forces(hamiltonian: &Hamiltonian, positions: &[f64], step: f64) -> Vec<f64> {
    let mut forces = vec![0.0; positions.len()];
    for index in 0..positions.len() {
        let mut plus = positions.to_vec();
        let mut minus = positions.to_vec();
        plus[index] += step;
        minus[index] -= step;
        let energy_plus = hamiltonian
            .evaluate_reference(&plus)
            .unwrap()
            .energy_kj_per_mol;
        let energy_minus = hamiltonian
            .evaluate_reference(&minus)
            .unwrap()
            .energy_kj_per_mol;
        forces[index] = -(energy_plus - energy_minus) / (2.0 * step);
    }
    forces
}

#[test]
fn harmonic_bond_matches_hand_calculation() {
    let atom = atoms(2);
    let hamiltonian = hamiltonian(PotentialTerm::BondHarmonic {
        atoms: [atom[0], atom[1]],
        force_constant_kj_per_mol_nm2: 1000.0,
        equilibrium: Length::new(0.1),
        source: "hand calculation".into(),
    });
    let positions = [0.0, 0.0, 0.0, 0.12, 0.0, 0.0];
    let evaluation = hamiltonian.evaluate_reference(&positions).unwrap();
    assert_close(evaluation.energy_kj_per_mol, 0.2, 1.0e-14);
    let expected_forces = [20.0, 0.0, 0.0, -20.0, 0.0, 0.0];
    for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(expected_forces) {
        assert_close(*actual, expected, 1.0e-12);
    }
}

#[test]
fn harmonic_angle_matches_hand_calculation_and_finite_difference() {
    let atom = atoms(3);
    let equilibrium = Angle::new(std::f64::consts::FRAC_PI_2);
    let force_constant = 10.0;
    let hamiltonian = hamiltonian(PotentialTerm::AngleHarmonic {
        atoms: [atom[0], atom[1], atom[2]],
        force_constant_kj_per_mol_rad2: force_constant,
        equilibrium,
        source: "finite difference".into(),
    });
    let positions = [0.11, 0.02, 0.0, 0.0, 0.0, 0.0, -0.03, 0.13, 0.01];
    let evaluation = hamiltonian.evaluate_reference(&positions).unwrap();

    let left = [positions[0], positions[1], positions[2]];
    let right = [positions[6], positions[7], positions[8]];
    let dot = left[0] * right[0] + left[1] * right[1] + left[2] * right[2];
    let left_norm = (left[0].powi(2) + left[1].powi(2) + left[2].powi(2)).sqrt();
    let right_norm = (right[0].powi(2) + right[1].powi(2) + right[2].powi(2)).sqrt();
    let angle = (dot / (left_norm * right_norm)).acos();
    let expected_energy = 0.5 * force_constant * (angle - equilibrium.as_rad()).powi(2);
    assert_close(evaluation.energy_kj_per_mol, expected_energy, 1.0e-14);

    let numeric = finite_difference_forces(&hamiltonian, &positions, 1.0e-6);
    for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(numeric) {
        assert_close(*actual, expected, 2.0e-7);
    }
}

#[test]
fn periodic_dihedral_matches_finite_difference_for_positive_negative_and_wrapped_angles() {
    let atom = atoms(4);
    let force_constant = 2.5;
    let periodicity = 3;
    let phase = Angle::new(0.7);
    let hamiltonian = hamiltonian(PotentialTerm::DihedralPeriodic {
        atoms: [atom[0], atom[1], atom[2], atom[3]],
        kind: DihedralKind::Proper,
        force_constant_kj_per_mol: force_constant,
        periodicity,
        phase,
        source: "finite difference".into(),
    });
    let configurations = [
        [
            0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.10, 0.0, 0.05, 0.12, 0.08,
        ],
        [
            0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.10, 0.0, 0.05, 0.12, -0.08,
        ],
        [
            0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.10, 0.0, -0.05, 0.12, 0.08,
        ],
    ];
    for positions in configurations {
        let evaluation = hamiltonian.evaluate_reference(&positions).unwrap();
        let numeric = finite_difference_forces(&hamiltonian, &positions, 1.0e-6);
        for (component, (actual, expected)) in evaluation
            .forces_kj_per_mol_nm
            .iter()
            .zip(numeric)
            .enumerate()
        {
            assert_close(*actual, expected, 2.0e-6 * (1.0 + expected.abs()));
            assert!(
                actual.is_finite(),
                "force component {component} is not finite"
            );
        }
        for component in 0..3 {
            let net = evaluation.forces_kj_per_mol_nm[component]
                + evaluation.forces_kj_per_mol_nm[3 + component]
                + evaluation.forces_kj_per_mol_nm[6 + component]
                + evaluation.forces_kj_per_mol_nm[9 + component];
            assert_close(net, 0.0, 1.0e-12);
        }
    }
}

#[test]
fn lennard_jones_matches_hand_calculation_and_finite_difference() {
    let atom = atoms(2);
    let sigma = 0.32;
    let epsilon = 0.8;
    let hamiltonian = hamiltonian(PotentialTerm::NonbondedLj126 {
        atoms: [atom[0], atom[1]],
        sigma: Length::new(sigma),
        epsilon_kj_per_mol: epsilon,
        source: "finite difference".into(),
    });
    let positions = [0.0, 0.0, 0.0, 0.36, 0.0, 0.0];
    let evaluation = hamiltonian.evaluate_reference(&positions).unwrap();
    let sr6 = (sigma / 0.36).powi(6);
    let expected_energy = 4.0 * epsilon * (sr6 * sr6 - sr6);
    assert_close(evaluation.energy_kj_per_mol, expected_energy, 1.0e-14);
    let numeric = finite_difference_forces(&hamiltonian, &positions, 1.0e-7);
    for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(numeric) {
        assert_close(*actual, expected, 1.0e-7);
    }
}

#[test]
fn explicit_terms_accumulate_across_molecules_without_implicit_pairs() {
    let atom = atoms(3);
    let bond = PotentialTerm::BondHarmonic {
        atoms: [atom[0], atom[1]],
        force_constant_kj_per_mol_nm2: 100.0,
        equilibrium: Length::new(0.1),
        source: "molecule A".into(),
    };
    let coulomb = PotentialTerm::NonbondedCoulomb {
        atoms: [atom[1], atom[2]],
        charge_product_e2: 0.25,
        source: "molecule A to B".into(),
    };
    let combined = Hamiltonian {
        terms: vec![bond.clone(), coulomb.clone()],
        pairwise: None,
        nonbonded: nonbonded_rules(),
        settings: settings(),
    };
    let positions = [0.0, 0.0, 0.0, 0.12, 0.0, 0.0, 0.12, 0.3, 0.0];
    let evaluation = combined.evaluate_reference(&positions).unwrap();
    let bond_evaluation = hamiltonian(bond).evaluate_reference(&positions).unwrap();
    let coulomb_evaluation = hamiltonian(coulomb).evaluate_reference(&positions).unwrap();
    assert_close(
        evaluation.energy_kj_per_mol,
        bond_evaluation.energy_kj_per_mol + coulomb_evaluation.energy_kj_per_mol,
        1.0e-14,
    );
    for index in 0..positions.len() {
        assert_close(
            evaluation.forces_kj_per_mol_nm[index],
            bond_evaluation.forces_kj_per_mol_nm[index]
                + coulomb_evaluation.forces_kj_per_mol_nm[index],
            1.0e-12,
        );
    }
}

#[test]
fn validate_and_reference_evaluation_reject_invalid_inputs() {
    let structure = structure(4);
    let atom = atoms(4);
    let mut invalid = hamiltonian(PotentialTerm::DihedralPeriodic {
        atoms: [atom[0], atom[1], atom[2], atom[3]],
        kind: DihedralKind::Proper,
        force_constant_kj_per_mol: 1.0,
        periodicity: 0,
        phase: Angle::new(0.0),
        source: "invalid".into(),
    });
    assert!(invalid.validate(&structure).is_err());
    assert!(invalid.evaluate_reference(&[0.0; 12]).is_err());

    let out_of_bounds = hamiltonian(PotentialTerm::NonbondedCoulomb {
        atoms: [atom[0], AtomId::from_raw(99)],
        charge_product_e2: 1.0,
        source: "invalid".into(),
    });
    assert!(out_of_bounds.validate(&structure).is_err());
    assert!(out_of_bounds.evaluate_reference(&[0.0; 12]).is_err());

    let valid = hamiltonian(PotentialTerm::NonbondedCoulomb {
        atoms: [atom[0], atom[1]],
        charge_product_e2: 1.0,
        source: "valid".into(),
    });
    assert!(valid.validate(&structure).is_ok());
    assert!(valid.evaluate_reference(&[0.0, 0.0, 0.0]).is_err());
    assert!(valid.evaluate_reference(&[0.0, 0.0, 0.0, 1.0]).is_err());
    assert!(valid
        .evaluate_reference(&[0.0, 0.0, 0.0, f64::NAN, 1.0, 0.0])
        .is_err());
    assert!(valid
        .evaluate_reference(&[0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        .is_err());

    invalid.terms[0] = PotentialTerm::NonbondedCoulomb {
        atoms: [atom[0], atom[1]],
        charge_product_e2: 1.0,
        source: "valid term".into(),
    };
    invalid.settings.cutoff = Some(Length::new(0.0));
    assert!(invalid.validate(&structure).is_err());
    invalid.settings.cutoff = Some(Length::new(1.0));
    invalid.settings.switch_distance = Some(Length::new(1.0));
    assert!(invalid.validate(&structure).is_err());
    invalid.settings.switch_distance = None;
    invalid.settings.dielectric_constant = Some(0.0);
    assert!(invalid.validate(&structure).is_ok());
    invalid.settings.dielectric_constant = Some(-1.0);
    assert!(invalid.validate(&structure).is_err());
}

#[test]
fn coulomb_matches_hand_calculation_and_finite_difference() {
    let atom = atoms(2);
    let charge_product = -0.75;
    let hamiltonian = hamiltonian(PotentialTerm::NonbondedCoulomb {
        atoms: [atom[0], atom[1]],
        charge_product_e2: charge_product,
        source: "finite difference".into(),
    });
    let positions = [0.0, 0.0, 0.0, 0.0, 0.42, 0.0];
    let evaluation = hamiltonian.evaluate_reference(&positions).unwrap();
    let expected_energy = 138.935_457_644_076_5 * charge_product / 0.42;
    assert_close(evaluation.energy_kj_per_mol, expected_energy, 1.0e-14);
    let numeric = finite_difference_forces(&hamiltonian, &positions, 1.0e-7);
    for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(numeric) {
        assert_close(*actual, expected, 1.0e-7);
    }
}

#[test]
fn dihedral_angle_follows_the_iupac_convention() {
    // With U = 1 + cos(phi - phase), a phase of 90 degrees also fixes the sign.
    let energy = |last: [f64; 3], phase: f64| {
        let atom = atoms(4);
        let hamiltonian = hamiltonian(PotentialTerm::DihedralPeriodic {
            atoms: [atom[0], atom[1], atom[2], atom[3]],
            kind: DihedralKind::Proper,
            force_constant_kj_per_mol: 1.0,
            periodicity: 1,
            phase: Angle::new(phase),
            source: "convention".into(),
        });
        let mut positions = vec![0.1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.1];
        positions.extend(last);
        hamiltonian
            .evaluate_reference(&positions)
            .unwrap()
            .energy_kj_per_mol
    };
    let right_angle = std::f64::consts::FRAC_PI_2;
    assert_close(energy([0.1, 0.0, 0.1], 0.0), 2.0, 1.0e-12); // cis, phi = 0
    assert_close(energy([-0.1, 0.0, 0.1], 0.0), 0.0, 1.0e-12); // trans, phi = pi
                                                               // Looking from atom 2 to atom 3 (+z), clockwise from +x is +y.
    assert_close(energy([0.0, 0.1, 0.1], right_angle), 2.0, 1.0e-12);
    assert_close(energy([0.0, -0.1, 0.1], right_angle), 0.0, 1.0e-12);
}
