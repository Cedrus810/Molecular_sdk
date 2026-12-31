#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{Angle, AtomId, Length, NewAtom, Structure};
use mol_model::{
    BoundaryCondition, CombinationRule, DihedralKind, ForceSwitch, Hamiltonian,
    LongRangeElectrostatics, NonbondedRules, PotentialSwitch, PotentialTerm, SimulationSettings,
    Topology, VirtualSiteGeometry,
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
        pme: None,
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
        cmap_grids: Vec::new(),
        torsion_tables: Vec::new(),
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
fn virtual_site_forces_match_finite_differences_and_site_force_is_zero() {
    let atom = atoms(4);
    let mut topology = Topology::new();
    topology
        .add_virtual_site_with_geometry(
            atom[3],
            vec![atom[0], atom[1]],
            VirtualSiteGeometry::Linear {
                weights: vec![0.25, 0.75],
            },
        )
        .unwrap();
    let hamiltonian = hamiltonian(PotentialTerm::BondHarmonic {
        atoms: [atom[3], atom[2]],
        force_constant_kj_per_mol_nm2: 1000.0,
        equilibrium: Length::new(0.1),
        source: "virtual-site finite difference".into(),
    });
    let positions = [0.0, 0.0, 0.0, 0.2, 0.0, 0.0, 0.1, 0.1, 0.0, 9.0, 9.0, 9.0];
    let evaluation = hamiltonian
        .evaluate_reference_with_topology(&positions, &topology)
        .unwrap();
    assert_eq!(evaluation.forces_kj_per_mol_nm[9..12], [0.0, 0.0, 0.0]);
    for index in 0..9 {
        let mut plus = positions.to_vec();
        let mut minus = positions.to_vec();
        plus[index] += 1.0e-7;
        minus[index] -= 1.0e-7;
        let energy_plus = hamiltonian
            .evaluate_reference_with_topology(&plus, &topology)
            .unwrap()
            .energy_kj_per_mol;
        let energy_minus = hamiltonian
            .evaluate_reference_with_topology(&minus, &topology)
            .unwrap()
            .energy_kj_per_mol;
        let expected = -(energy_plus - energy_minus) / 2.0e-7;
        assert_close(evaluation.forces_kj_per_mol_nm[index], expected, 1.0e-6);
    }
}

#[test]
fn out_of_plane_virtual_site_forces_match_finite_differences_and_site_force_is_zero() {
    let atom = atoms(5);
    let mut topology = Topology::new();
    topology
        .add_virtual_site_with_geometry(
            atom[4],
            vec![atom[0], atom[1], atom[2]],
            VirtualSiteGeometry::OutOfPlane {
                weights: [1.689_816_52, -0.344_908_26, -0.344_908_26],
                cross_coefficient: 6.443_790_3,
            },
        )
        .unwrap();
    let hamiltonian = hamiltonian(PotentialTerm::BondHarmonic {
        atoms: [atom[4], atom[3]],
        force_constant_kj_per_mol_nm2: 1000.0,
        equilibrium: Length::new(0.1),
        source: "out-of-plane virtual-site finite difference".into(),
    });
    let positions = [
        0.0, 0.0, 0.0, // parent 0 (O)
        0.09572, 0.0, 0.0, // parent 1 (H1)
        -0.02399, 0.09266, 0.0, // parent 2 (H2)
        0.05, -0.04, 0.18, // probe atom 3
        9.0, 9.0, 9.0, // virtual site 4 (reconstructed)
    ];
    let evaluation = hamiltonian
        .evaluate_reference_with_topology(&positions, &topology)
        .unwrap();
    assert_eq!(evaluation.forces_kj_per_mol_nm[12..15], [0.0, 0.0, 0.0]);
    for index in 0..12 {
        let mut plus = positions.to_vec();
        let mut minus = positions.to_vec();
        plus[index] += 1.0e-7;
        minus[index] -= 1.0e-7;
        let energy_plus = hamiltonian
            .evaluate_reference_with_topology(&plus, &topology)
            .unwrap()
            .energy_kj_per_mol;
        let energy_minus = hamiltonian
            .evaluate_reference_with_topology(&minus, &topology)
            .unwrap()
            .energy_kj_per_mol;
        let expected = -(energy_plus - energy_minus) / 2.0e-7;
        assert_close(evaluation.forces_kj_per_mol_nm[index], expected, 1.0e-5);
    }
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
fn urey_bradley_matches_hand_calculation_and_finite_difference() {
    let atom = atoms(3);
    let force_constant = 1000.0;
    let equilibrium = Length::new(0.18);
    let hamiltonian = hamiltonian(PotentialTerm::UreyBradley {
        atoms: [atom[0], atom[1], atom[2]],
        force_constant_kj_per_mol_nm2: force_constant,
        equilibrium,
        source: "Urey-Bradley finite difference".into(),
    });
    let positions = [0.0, 0.0, 0.0, 0.1, 0.1, 0.0, 0.2, 0.0, 0.0];
    let evaluation = hamiltonian.evaluate_reference(&positions).unwrap();
    assert_close(evaluation.energy_kj_per_mol, 0.2, 1.0e-14);
    assert_eq!(evaluation.forces_kj_per_mol_nm[3..6], [0.0, 0.0, 0.0]);
    let numeric = finite_difference_forces(&hamiltonian, &positions, 1.0e-7);
    for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(numeric) {
        assert_close(*actual, expected, 1.0e-7);
    }
}

#[test]
fn harmonic_improper_matches_finite_difference_and_is_continuous_at_pi() {
    let atom = atoms(4);
    let force_constant = 3.7;
    let equilibrium = Angle::new(2.9);
    let model = hamiltonian(PotentialTerm::ImproperHarmonic {
        atoms: [atom[0], atom[1], atom[2], atom[3]],
        force_constant_kj_per_mol_rad2: force_constant,
        equilibrium,
        source: "harmonic improper finite difference".into(),
    });
    let positions = [
        0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.10, 0.0, 0.05, 0.12, 0.08,
    ];
    let evaluation = model.evaluate_reference(&positions).unwrap();
    let numeric = finite_difference_forces(&model, &positions, 1.0e-7);
    for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(numeric) {
        assert_close(*actual, expected, 2.0e-6 * (1.0 + expected.abs()));
    }

    let boundary = hamiltonian(PotentialTerm::ImproperHarmonic {
        atoms: [atom[0], atom[1], atom[2], atom[3]],
        force_constant_kj_per_mol_rad2: force_constant,
        equilibrium: Angle::new(std::f64::consts::PI),
        source: "harmonic improper boundary".into(),
    });
    let positive = [
        0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.10, 0.0, 0.05, 0.12, 0.08,
    ];
    let negative = [
        0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.10, 0.0, 0.05, 0.12, -0.08,
    ];
    let positive = boundary.evaluate_reference(&positive).unwrap();
    let negative = boundary.evaluate_reference(&negative).unwrap();
    assert_close(
        positive.energy_kj_per_mol,
        negative.energy_kj_per_mol,
        1.0e-12,
    );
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
        cmap_grids: Vec::new(),
        torsion_tables: Vec::new(),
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

#[test]
fn cmap_bicubic_spline_matches_grid_values_finite_differences_and_openmm_layout() {
    let n = 8;
    let mut energies = vec![0.0; n * n];
    for i in 0..n {
        let phi = -std::f64::consts::PI + (i as f64) * std::f64::consts::TAU / (n as f64);
        for j in 0..n {
            let psi = -std::f64::consts::PI + (j as f64) * std::f64::consts::TAU / (n as f64);
            energies[i * n + j] =
                2.5 * (phi - 0.3).cos() + 1.7 * (2.0 * psi + 0.5).sin() + 0.9 * (phi + psi).cos();
        }
    }
    let grid = mol_model::CmapGrid::new(n, energies.clone()).unwrap();
    for i in 0..n {
        let phi = -std::f64::consts::PI + (i as f64) * std::f64::consts::TAU / (n as f64);
        for j in 0..n {
            let psi = -std::f64::consts::PI + (j as f64) * std::f64::consts::TAU / (n as f64);
            let (e, _, _) = grid.evaluate(phi, psi).unwrap();
            assert_close(e, energies[i * n + j], 1.0e-12);
        }
    }
    let omm = grid.to_openmm_layout().unwrap();
    let roundtrip = mol_model::CmapGrid::from_openmm_layout(n, &omm).unwrap();
    assert_eq!(roundtrip, grid);
    assert_close(omm[(n / 2 + 1) * n + (n / 2)], energies[1], 1.0e-14);

    let atom = atoms(5);
    let model = Hamiltonian {
        terms: vec![PotentialTerm::Cmap {
            atoms: [atom[0], atom[1], atom[2], atom[3], atom[4]],
            grid: 0,
            source: "cmap finite difference".into(),
        }],
        cmap_grids: vec![grid],
        torsion_tables: Vec::new(),
        pairwise: None,
        nonbonded: nonbonded_rules(),
        settings: settings(),
    };
    let positions = [
        0.0, 0.14, 0.02, 0.0, 0.0, 0.0, 0.15, 0.01, -0.02, 0.22, -0.09, 0.11, 0.34, -0.03, 0.19,
    ];
    let evaluation = model.evaluate_reference(&positions).unwrap();
    let numerical = finite_difference_forces(&model, &positions, 1.0e-7);
    for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(&numerical) {
        assert_close(*actual, *expected, 1.0e-5);
    }
    for axis in 0..3 {
        let net: f64 = (0..5)
            .map(|a| evaluation.forces_kj_per_mol_nm[a * 3 + axis])
            .sum();
        assert_close(net, 0.0, 1.0e-12);
    }
}

#[test]
fn ryckaert_bellemans_and_position_restraint_forces_match_finite_differences() {
    let atom = atoms(4);
    let positions = [
        0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.10, 0.0, 0.05, 0.12, 0.08,
    ];
    let restraint = PotentialTerm::PositionRestraint {
        atoms: [atom[3]],
        force_constants_kj_per_mol_nm2: [1000.0, 500.0, 0.0],
        reference_nm: [0.03, 0.13, 0.5],
        source: "test".into(),
    };
    let energy = hamiltonian(restraint.clone())
        .evaluate_reference(&positions)
        .unwrap()
        .energy_kj_per_mol;
    assert_close(
        energy,
        0.5 * 1000.0 * 4.0e-4 + 0.5 * 500.0 * 1.0e-4,
        1.0e-12,
    );
    let torsion = PotentialTerm::DihedralRyckaertBellemans {
        atoms: [atom[0], atom[1], atom[2], atom[3]],
        coefficients_kj_per_mol: [9.28, 12.16, -13.12, -3.06, 26.24, -31.5],
        source: "test".into(),
    };
    for term in [restraint, torsion] {
        let hamiltonian = hamiltonian(term);
        let evaluation = hamiltonian.evaluate_reference(&positions).unwrap();
        let numeric = finite_difference_forces(&hamiltonian, &positions, 1.0e-6);
        for (actual, expected) in evaluation.forces_kj_per_mol_nm.iter().zip(numeric) {
            assert_close(*actual, expected, 2.0e-6 * (1.0 + expected.abs()));
        }
    }
}

#[test]
fn flat_bottom_restraints_act_on_one_side_of_the_boundary() {
    let term =
        |axes: [bool; 3], radius_nm: f64, inverted: bool| PotentialTerm::FlatBottomRestraint {
            atoms: [atoms(1)[0]],
            axes,
            radius_nm,
            inverted,
            force_constant_kj_per_mol_nm2: 200.0,
            reference_nm: [1.0, 1.0, 1.0],
            source: "test".to_owned(),
        };
    let evaluate = |term: PotentialTerm, position: [f64; 3]| {
        let result = hamiltonian(term).evaluate_reference(&position).unwrap();
        (result.energy_kj_per_mol, result.forces_kj_per_mol_nm)
    };
    // 0.3 and 0.4 along x and y make 0.5; z does not count for the cylinder.
    let place = [1.3, 1.4, 5.0];
    let cylinder = [true, true, false];
    let (energy, force) = evaluate(term(cylinder, 0.2, false), place);
    assert!((energy - 0.5 * 200.0 * 0.09).abs() < 1.0e-12);
    for (actual, expected) in force.iter().zip([-36.0, -48.0, 0.0]) {
        assert!((actual - expected).abs() < 1.0e-12);
    }
    assert_eq!(evaluate(term(cylinder, 0.6, false), place).0, 0.0);
    let (energy, force) = evaluate(term(cylinder, 0.6, true), place);
    assert!((energy - 0.5 * 200.0 * 0.01).abs() < 1.0e-12);
    assert!(force[0] > 0.0 && force[1] > 0.0 && force[2] == 0.0);
    assert_eq!(evaluate(term(cylinder, 0.2, true), place).0, 0.0);
    // At the center the direction is undefined and the force zero.
    let (energy, force) = evaluate(term([true; 3], 0.1, true), [1.0; 3]);
    assert!((energy - 1.0).abs() < 1.0e-12 && force == [0.0; 3]);
    assert!(hamiltonian(term([false; 3], 0.1, false))
        .validate(&structure(1))
        .is_err());
}
