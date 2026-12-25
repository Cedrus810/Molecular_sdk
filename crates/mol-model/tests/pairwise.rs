#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{AtomId, Cell, Length, Periodicity};
use mol_model::{
    BoundaryCondition, CombinationRule, ForceSwitch, Hamiltonian, LjParameters,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialSwitch, PotentialTerm,
    SimulationSettings,
};

const CHARGES: [f64; 5] = [0.4, -0.3, 0.2, -0.5, 0.2];
const TYPES: [usize; 5] = [0, 1, 0, 1, 1];
const POSITIONS: [f64; 15] = [
    0.05, 0.10, 0.02, 0.42, 0.11, 0.07, 0.95, 0.90, 0.15, 0.50, 0.55, 0.93, 0.12, 0.60, 0.48,
];

fn atom(index: usize) -> AtomId {
    AtomId::from_index(index).unwrap()
}

fn pairwise() -> PairwiseNonbonded {
    PairwiseNonbonded {
        charges_e: CHARGES.to_vec(),
        type_indexes: TYPES.to_vec(),
        type_count: 2,
        // Type pairs (0, 0), (0, 1), (1, 1); the mixed entry follows no rule.
        lj: vec![
            LjParameters::new(Length::new(0.30), 0.5),
            LjParameters::new(Length::new(0.27), 0.9),
            LjParameters::new(Length::new(0.25), 0.2),
        ],
        excluded: vec![[atom(0), atom(1)], [atom(2), atom(4)]],
        source: "test".to_owned(),
    }
}

fn hamiltonian(terms: Vec<PotentialTerm>, pairwise: Option<PairwiseNonbonded>) -> Hamiltonian {
    Hamiltonian {
        terms,
        pairwise,
        nonbonded: NonbondedRules {
            combination_rule: CombinationRule::LorentzBerthelot,
            charge_scale_12: 0.0,
            charge_scale_13: 0.0,
            charge_scale_14: 1.0,
            lj_scale_12: 0.0,
            lj_scale_13: 0.0,
            lj_scale_14: 1.0,
        },
        settings: SimulationSettings {
            boundary: BoundaryCondition::Periodic,
            long_range_electrostatics: LongRangeElectrostatics::ReactionField,
            cutoff: Some(Length::new(0.45)),
            force_switch: ForceSwitch::None,
            lj_potential_switch: PotentialSwitch::None,
            coulomb_potential_switch: PotentialSwitch::None,
            switch_distance: None,
            dielectric_constant: Some(1.0),
            reaction_field_dielectric_constant: Some(78.3),
        },
    }
}

#[test]
fn pairwise_parameters_equal_the_expanded_explicit_pairs() {
    let model = pairwise();
    let mut terms = Vec::new();
    for first in 0..5 {
        for second in first + 1..5 {
            let atoms = [atom(first), atom(second)];
            if model.excluded.contains(&atoms) {
                continue;
            }
            let lj = model.lj_parameters(TYPES[first], TYPES[second]).unwrap();
            terms.push(PotentialTerm::NonbondedLj126 {
                atoms,
                sigma: lj.sigma,
                epsilon_kj_per_mol: lj.epsilon_kj_per_mol,
                source: String::new(),
            });
            terms.push(PotentialTerm::NonbondedCoulomb {
                atoms,
                charge_product_e2: CHARGES[first] * CHARGES[second],
                source: String::new(),
            });
        }
    }
    let expected = hamiltonian(terms, None)
        .evaluate_reference(&POSITIONS)
        .unwrap();
    let actual = hamiltonian(Vec::new(), Some(model))
        .evaluate_reference(&POSITIONS)
        .unwrap();
    assert!((actual.energy_kj_per_mol - expected.energy_kj_per_mol).abs() < 1.0e-9);
    for (actual, expected) in actual
        .forces_kj_per_mol_nm
        .iter()
        .zip(&expected.forces_kj_per_mol_nm)
    {
        assert!((actual - expected).abs() < 1.0e-9 * (1.0 + expected.abs()));
    }
}

#[test]
fn periodic_evaluation_is_translation_invariant_and_forces_match_differences() {
    let model = hamiltonian(Vec::new(), Some(pairwise()));
    let vectors = [[1.0, 0.0, 0.0], [0.2, 1.0, 0.0], [0.1, -0.2, 1.0]];
    for cell in [
        Cell::orthogonal([1.0; 3], [Periodicity::Periodic; 3]).unwrap(),
        Cell::new(vectors, [Periodicity::Periodic; 3]).unwrap(),
    ] {
        let energy = |positions: &[f64]| {
            model
                .evaluate_reference_in_cell(positions, &cell)
                .unwrap()
                .energy_kj_per_mol
        };
        let reference = model.evaluate_reference_in_cell(&POSITIONS, &cell).unwrap();
        let mut moved = POSITIONS;
        for axis in 0..3 {
            moved[6 + axis] += 2.0 * cell.vectors[1][axis] - cell.vectors[2][axis];
        }
        assert!((energy(&moved) - reference.energy_kj_per_mol).abs() < 1.0e-8);
        for component in 0..15 {
            let shifted = |step: f64| {
                let mut positions = POSITIONS;
                positions[component] += step;
                energy(&positions)
            };
            let numeric = -(shifted(1.0e-6) - shifted(-1.0e-6)) / 2.0e-6;
            let analytic = reference.forces_kj_per_mol_nm[component];
            assert!(
                (numeric - analytic).abs() < 1.0e-4 * (1.0 + analytic.abs()),
                "component {component}: {numeric} vs {analytic}"
            );
        }
    }
}

#[test]
fn potential_shifts_change_energy_but_not_forces() {
    let pairwise = PairwiseNonbonded {
        charges_e: vec![0.4, -0.3],
        type_indexes: vec![0, 0],
        type_count: 1,
        lj: vec![LjParameters::new(Length::new(0.30), 0.5)],
        excluded: Vec::new(),
        source: "shift test".to_owned(),
    };
    let mut model = hamiltonian(Vec::new(), Some(pairwise));
    model.settings.long_range_electrostatics = LongRangeElectrostatics::Cutoff;
    model.settings.cutoff = Some(Length::new(0.9));
    model.settings.dielectric_constant = Some(1.0);
    model.settings.reaction_field_dielectric_constant = None;
    let cell = Cell::orthogonal([2.0; 3], [Periodicity::Periodic; 3]).unwrap();
    let positions = [0.0, 0.0, 0.0, 0.5, 0.0, 0.0];
    let unshifted = model.evaluate_reference_in_cell(&positions, &cell).unwrap();

    model.settings.lj_potential_switch = PotentialSwitch::Shift;
    model.settings.coulomb_potential_switch = PotentialSwitch::Shift;
    let shifted = model.evaluate_reference_in_cell(&positions, &cell).unwrap();

    let cutoff_sr6 = (0.30_f64 / 0.9).powi(6);
    let lj_at_cutoff = 4.0 * 0.5 * (cutoff_sr6 * cutoff_sr6 - cutoff_sr6);
    let coulomb_at_cutoff = 138.935_457_644_076_5 * (0.4 * -0.3) / 0.9;
    let self_at_cutoff = 138.935_457_644_076_5 * 0.5 * (0.4_f64.powi(2) + (-0.3_f64).powi(2)) / 0.9;
    let expected = unshifted.energy_kj_per_mol - lj_at_cutoff - coulomb_at_cutoff - self_at_cutoff;
    assert!((shifted.energy_kj_per_mol - expected).abs() < 1.0e-12);
    for (shifted, unshifted) in shifted
        .forces_kj_per_mol_nm
        .iter()
        .zip(&unshifted.forces_kj_per_mol_nm)
    {
        assert!((shifted - unshifted).abs() < 1.0e-12);
    }
}

#[test]
fn invalid_parameters_and_unsupported_settings_are_rejected() {
    let cell = Cell::orthogonal([1.0; 3], [Periodicity::Periodic; 3]).unwrap();
    let small = Cell::orthogonal([0.8; 3], [Periodicity::Periodic; 3]).unwrap();
    let valid = hamiltonian(Vec::new(), Some(pairwise()));
    assert!(valid.evaluate_reference_in_cell(&POSITIONS, &cell).is_ok());
    assert!(valid
        .evaluate_reference_in_cell(&POSITIONS, &small)
        .is_err());
    assert!(valid.evaluate_reference(&POSITIONS[..12]).is_err());
    let mut pme = valid.clone();
    pme.settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    assert!(pme.evaluate_reference_in_cell(&POSITIONS, &cell).is_err());

    let corrupt: [fn(&mut PairwiseNonbonded); 5] = [
        |model| model.type_indexes[0] = 2,
        |model| model.charges_e[0] = f64::NAN,
        |model| model.excluded.reverse(),
        |model| model.excluded[0].reverse(),
        |model| {
            model.lj.pop();
        },
    ];
    for change in corrupt {
        let mut model = pairwise();
        assert!(model.validate(5).is_ok());
        change(&mut model);
        assert!(model.validate(5).is_err());
        assert!(hamiltonian(Vec::new(), Some(model))
            .evaluate_reference(&POSITIONS)
            .is_err());
    }
}
