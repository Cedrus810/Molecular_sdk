#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{AtomId, BondOrder, Cell, Frame, Length, NewAtom, Periodicity, Structure, Time};
use mol_model::{
    BoundaryCondition, CombinationRule, ForceSwitch, Hamiltonian, LjParameters,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialSwitch, PotentialTerm,
    SimulationSettings, Topology, TorsionTable,
};
use mol_ops::{ConflictPolicy, CrossLjOverride, MergeInput, MergeOptions, SystemMerger};

const COULOMB: f64 = 138.935_457_644_076_5;

fn atom(index: usize) -> AtomId {
    AtomId::from_index(index).unwrap()
}

#[derive(Clone)]
struct System {
    structure: Structure,
    topology: Topology,
    hamiltonian: Hamiltonian,
    cell: Option<Cell>,
    frame: Option<Frame>,
}

impl System {
    fn input(&self) -> MergeInput<'_> {
        MergeInput {
            structure: &self.structure,
            topology: &self.topology,
            hamiltonian: &self.hamiltonian,
            cell: self.cell,
            frame: self.frame.as_ref(),
        }
    }

    fn pairwise(&mut self) -> &mut PairwiseNonbonded {
        self.hamiltonian.pairwise.as_mut().unwrap()
    }
}

/// A bonded pair followed by a free atom, with one LJ type per element.
fn system(chain: Option<&str>, sigma: [f64; 2], origin: f64) -> System {
    let mut structure = Structure::new();
    let chain = chain.map(|name| structure.add_chain(name, Some(name.to_owned())).unwrap());
    let residue = structure.add_residue("MOL", Some(5), chain).unwrap();
    for (index, element) in ["C", "O", "C"].into_iter().enumerate() {
        structure
            .add_atom(
                NewAtom::new(format!("{element}{index}"))
                    .with_element(element)
                    .with_source_number(index as u32 + 1)
                    .with_residue(residue, chain),
            )
            .unwrap();
    }
    structure
        .add_bond(atom(0), atom(1), BondOrder::Single)
        .unwrap();
    let mut topology = Topology::new();
    topology.add_bond(atom(0), atom(1)).unwrap();
    topology.add_exclusion(atom(0), atom(1)).unwrap();
    let diagonal = [
        LjParameters::new(Length::new(sigma[0]), 0.4),
        LjParameters::new(Length::new(sigma[1]), 0.9),
    ];
    let mixed = LjParameters::new(
        Length::new(0.5 * (sigma[0] + sigma[1])),
        (0.4_f64 * 0.9).sqrt(),
    );
    let hamiltonian = Hamiltonian {
        terms: vec![PotentialTerm::BondHarmonic {
            atoms: [atom(0), atom(1)],
            force_constant_kj_per_mol_nm2: 1000.0,
            equilibrium: Length::new(0.12),
            source: "test".to_owned(),
        }],
        cmap_grids: Vec::new(),
        torsion_tables: Vec::new(),
        pairwise: Some(PairwiseNonbonded {
            charges_e: vec![0.3, -0.5, 0.2],
            type_indexes: vec![0, 1, 0],
            type_count: 2,
            lj: vec![diagonal[0], mixed, diagonal[1]],
            excluded: PairwiseNonbonded::excluded_pairs(&topology),
            source: "test".to_owned(),
        }),
        nonbonded: NonbondedRules {
            combination_rule: CombinationRule::LorentzBerthelot,
            charge_scale_12: 0.0,
            charge_scale_13: 0.0,
            charge_scale_14: 0.5,
            lj_scale_12: 0.0,
            lj_scale_13: 0.0,
            lj_scale_14: 0.5,
        },
        settings: SimulationSettings {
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
        },
    };
    let frame = Frame::new(vec![
        origin,
        0.0,
        0.0,
        origin + 0.13,
        0.02,
        0.0,
        origin + 0.1,
        0.45,
        0.1,
    ])
    .unwrap();
    System {
        structure,
        topology,
        hamiltonian,
        cell: None,
        frame: Some(frame),
    }
}

fn energy(hamiltonian: &Hamiltonian, frame: &Frame) -> f64 {
    hamiltonian
        .evaluate_reference(frame.positions())
        .unwrap()
        .energy_kj_per_mol
}

/// Interaction of every atom of one system with every atom of the other.
fn cross_energy(first: &System, second: &System, mix: impl Fn(usize, usize) -> (f64, f64)) -> f64 {
    let (left, right) = (
        first.hamiltonian.pairwise.as_ref().unwrap(),
        second.hamiltonian.pairwise.as_ref().unwrap(),
    );
    let (a, b) = (
        first.frame.as_ref().unwrap().positions(),
        second.frame.as_ref().unwrap().positions(),
    );
    let mut total = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            let r = (0..3)
                .map(|axis| (a[i * 3 + axis] - b[j * 3 + axis]).powi(2))
                .sum::<f64>()
                .sqrt();
            let (sigma, epsilon) = mix(left.type_indexes[i], right.type_indexes[j]);
            let sr6 = (sigma / r).powi(6);
            total += 4.0 * epsilon * (sr6 * sr6 - sr6)
                + COULOMB * left.charges_e[i] * right.charges_e[j] / r;
        }
    }
    total
}

fn assert_energy(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 1.0e-10 * expected.abs().max(1.0),
        "{actual} vs {expected}"
    );
}

#[test]
fn merged_energy_is_the_sum_of_parts_and_the_cross_interaction() {
    let first = system(Some("A"), [0.34, 0.30], 0.0);
    let second = system(Some("B"), [0.25, 0.32], 1.0);
    let result =
        SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default()).unwrap();
    let merged = &result.system;
    let epsilon = [0.4_f64, 0.9];
    let cross = cross_energy(&first, &second, |i, j| {
        (
            0.5 * ([0.34, 0.30][i] + [0.25, 0.32][j]),
            (epsilon[i] * epsilon[j]).sqrt(),
        )
    });
    assert!(cross.abs() > 0.1);
    assert_energy(
        energy(&merged.hamiltonian, merged.frame.as_ref().unwrap()),
        energy(&first.hamiltonian, first.frame.as_ref().unwrap())
            + energy(&second.hamiltonian, second.frame.as_ref().unwrap())
            + cross,
    );
    let interactions = result.report.cross_interactions.as_ref().unwrap();
    assert_eq!(interactions.atom_pairs, 9);
    assert_eq!(interactions.lj_type_pairs_from_rule, 4);
    assert_eq!(merged.hamiltonian.pairwise.as_ref().unwrap().type_count, 4);
    assert_eq!(merged.topology.bonds[1].atoms, [atom(3), atom(4)]);
    assert_eq!(merged.structure.bonds[1].first, atom(3));
}

#[test]
fn provenance_maps_every_atom_both_ways() {
    let parts = [
        system(Some("A"), [0.34, 0.30], 0.0),
        system(Some("B"), [0.25, 0.32], 1.0),
        system(Some("C"), [0.25, 0.31], 2.0),
    ];
    let inputs = parts.iter().map(System::input).collect::<Vec<_>>();
    let report = SystemMerger::merge(&inputs, &MergeOptions::default())
        .unwrap()
        .report;
    for merged in 0..9 {
        let (input, local) = report.source_of(atom(merged)).unwrap();
        assert_eq!((input, local.index()), (merged / 3, merged % 3));
        assert_eq!(report.merged_atom(input, local), Some(atom(merged)));
    }
    assert_eq!(report.source_of(atom(9)), None);
    assert_eq!(report.merged_atom(0, atom(3)), None);
}

#[test]
fn colliding_identifiers_become_unique_and_are_reported() {
    let first = system(Some("A"), [0.34, 0.30], 0.0);
    let second = system(Some("A"), [0.34, 0.30], 1.0);
    let result =
        SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default()).unwrap();
    let structure = &result.system.structure;
    assert_eq!(structure.chains[1].source_id.as_deref(), Some("B"));
    assert_eq!(structure.chains[1].name, "B");
    assert_eq!(result.report.renamed_chains.len(), 1);
    assert!(result.report.atoms_renumbered);
    assert_eq!(structure.atoms[5].source_number, Some(6));
    // Residue numbers are unique per chain and stay as they were.
    assert_eq!(structure.residues[1].source_number, Some(5));
    assert!(result.report.residues_renumbered.is_empty());

    let first = system(None, [0.34, 0.30], 0.0);
    let second = system(None, [0.34, 0.30], 1.0);
    let result =
        SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default()).unwrap();
    assert_eq!(result.system.structure.residues[1].source_number, Some(6));
    assert_eq!(result.report.residues_renumbered, vec![1]);
}

#[test]
fn identical_tables_share_types_and_keep_their_overrides_across_inputs() {
    let mut first = system(Some("A"), [0.34, 0.30], 0.0);
    first.pairwise().lj[1] = LjParameters::new(Length::new(0.29), 2.0);
    let mut second = first.clone();
    second.frame = system(None, [0.3, 0.3], 1.0).frame;
    let result =
        SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default()).unwrap();
    assert_eq!(result.report.origins[1].shares_lj_types_with, Some(0));
    let merged = &result.system;
    assert_eq!(merged.hamiltonian.pairwise.as_ref().unwrap().type_count, 2);
    let cross = cross_energy(&first, &second, |i, j| match (i, j) {
        (0, 0) => (0.34, 0.4),
        (1, 1) => (0.30, 0.9),
        _ => (0.29, 2.0),
    });
    assert_energy(
        energy(&merged.hamiltonian, merged.frame.as_ref().unwrap()),
        energy(&first.hamiltonian, first.frame.as_ref().unwrap())
            + energy(&second.hamiltonian, second.frame.as_ref().unwrap())
            + cross,
    );
    assert!(result.report.warnings.is_empty());
}

#[test]
fn different_parameters_never_overwrite_each_other_and_overrides_are_explicit() {
    let mut first = system(Some("A"), [0.34, 0.30], 0.0);
    first.pairwise().lj[1] = LjParameters::new(Length::new(0.29), 2.0);
    let second = system(Some("B"), [0.25, 0.32], 1.0);
    let special = LjParameters::new(Length::new(0.41), 0.05);
    let options = MergeOptions {
        cross_lj: vec![CrossLjOverride {
            first: (0, 1),
            second: (1, 0),
            parameters: special,
        }],
        ..MergeOptions::default()
    };
    let result = SystemMerger::merge(&[first.input(), second.input()], &options).unwrap();
    let pairwise = result.system.hamiltonian.pairwise.as_ref().unwrap();
    assert_eq!(
        pairwise.lj_parameters(0, 1).unwrap().epsilon_kj_per_mol,
        2.0
    );
    assert_eq!(pairwise.lj_parameters(1, 2), Some(special));
    assert_eq!(
        pairwise.lj_parameters(2, 2).unwrap().sigma,
        Length::new(0.25)
    );
    let interactions = result.report.cross_interactions.as_ref().unwrap();
    assert_eq!(interactions.lj_type_pairs_overridden, 1);
    assert_eq!(interactions.lj_type_pairs_from_rule, 3);
    assert_eq!(result.report.warnings.len(), 1);

    for (first_type, second_type) in [((0, 0), (0, 1)), ((0, 2), (1, 0)), ((2, 0), (1, 0))] {
        let options = MergeOptions {
            cross_lj: vec![CrossLjOverride {
                first: first_type,
                second: second_type,
                parameters: special,
            }],
            ..MergeOptions::default()
        };
        assert!(SystemMerger::merge(&[first.input(), second.input()], &options).is_err());
    }
}

#[test]
fn conflicting_cells_times_and_settings_need_an_explicit_policy() {
    let first = system(Some("A"), [0.34, 0.30], 0.0);
    let base = system(Some("B"), [0.25, 0.32], 1.0);

    let mut boxed = base.clone();
    boxed.cell = Some(Cell::orthogonal([3.0; 3], [Periodicity::Periodic; 3]).unwrap());
    let mut timed = base.clone();
    timed
        .frame
        .as_mut()
        .unwrap()
        .set_time(Some(Time::new(2.0)))
        .unwrap();
    let mut cut = base.clone();
    cut.hamiltonian.settings.cutoff = Some(Length::new(1.0));
    let cases = [
        (
            boxed,
            MergeOptions {
                cell: ConflictPolicy::UseFirst,
                ..MergeOptions::default()
            },
        ),
        (
            timed,
            MergeOptions {
                time: ConflictPolicy::UseFirst,
                ..MergeOptions::default()
            },
        ),
        (
            cut,
            MergeOptions {
                settings: ConflictPolicy::UseFirst,
                ..MergeOptions::default()
            },
        ),
    ];
    for (second, options) in cases {
        let inputs = [first.input(), second.input()];
        assert!(SystemMerger::merge(&inputs, &MergeOptions::default()).is_err());
        let result = SystemMerger::merge(&inputs, &options).unwrap();
        assert_eq!(result.report.warnings.len(), 1);
        assert_eq!(result.system.cell, None);
        assert_eq!(
            result.system.hamiltonian.settings,
            first.hamiltonian.settings
        );
    }
}

#[test]
fn cells_rounded_by_file_formats_count_as_equal() {
    let mut first = system(Some("A"), [0.34, 0.30], 0.0);
    let mut second = system(Some("B"), [0.34, 0.30], 1.0);
    first.cell = Some(Cell::orthogonal([3.123_456_7; 3], [Periodicity::Periodic; 3]).unwrap());
    second.cell = Some(Cell::orthogonal([3.123_46; 3], [Periodicity::Periodic; 3]).unwrap());
    let inputs = [first.input(), second.input()];
    let result = SystemMerger::merge(&inputs, &MergeOptions::default()).unwrap();
    assert_eq!(result.system.cell, first.cell);
    assert_eq!(result.system.frame.unwrap().cell().copied(), first.cell);
}

#[test]
fn undefined_cross_interactions_are_rejected() {
    let first = system(Some("A"), [0.34, 0.30], 0.0);
    let mut geometric = system(Some("B"), [0.25, 0.32], 1.0);
    geometric.hamiltonian.nonbonded.combination_rule = CombinationRule::Geometric;
    assert!(SystemMerger::merge(
        &[first.input(), geometric.input()],
        &MergeOptions::default()
    )
    .is_err());
    let mut bare = system(Some("B"), [0.25, 0.32], 1.0);
    bare.hamiltonian.pairwise = None;
    assert!(SystemMerger::merge(&[first.input(), bare.input()], &MergeOptions::default()).is_err());
    let mut missing = system(Some("B"), [0.25, 0.32], 1.0);
    missing.frame = None;
    assert!(
        SystemMerger::merge(&[first.input(), missing.input()], &MergeOptions::default()).is_err()
    );
    assert!(SystemMerger::merge(&[], &MergeOptions::default()).is_err());
}

#[test]
fn velocities_need_every_input_and_forces_are_dropped() {
    let mut first = system(Some("A"), [0.34, 0.30], 0.0);
    let mut second = system(Some("B"), [0.25, 0.32], 1.0);
    for part in [&mut first, &mut second] {
        let frame = part.frame.as_mut().unwrap();
        frame.set_velocities(Some(vec![0.1; 9])).unwrap();
        frame.set_forces(Some(vec![1.0; 9])).unwrap();
    }
    let result =
        SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default()).unwrap();
    let frame = result.system.frame.unwrap();
    assert_eq!(frame.velocities().unwrap().len(), 18);
    assert!(frame.forces().is_none());
    assert_eq!(result.report.warnings.len(), 1);

    second.frame.as_mut().unwrap().set_velocities(None).unwrap();
    let result =
        SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default()).unwrap();
    assert!(result.system.frame.unwrap().velocities().is_none());
    assert_eq!(result.report.warnings.len(), 2);
}

#[test]
fn merging_one_system_returns_it_unchanged() {
    let only = system(Some("A"), [0.34, 0.30], 0.0);
    let result = SystemMerger::merge(&[only.input()], &MergeOptions::default()).unwrap();
    assert_eq!(result.system.structure, only.structure);
    assert_eq!(result.system.topology, only.topology);
    assert_eq!(result.system.hamiltonian, only.hamiltonian);
    assert_eq!(result.system.frame, only.frame);
}

#[test]
fn merge_remaps_virtual_site_atoms_parents_and_geometries() {
    let mut first = system(Some("A"), [0.34, 0.30], 0.0);
    let mut second = system(Some("B"), [0.25, 0.32], 1.0);
    // Replace atom 2 in `first` and atom 2 in `second` with virtual sites (zero mass).
    first.structure.atoms[2].mass = Some(mol_core::Mass::new(0.0));
    second.structure.atoms[2].mass = Some(mol_core::Mass::new(0.0));
    let linear = mol_model::VirtualSiteGeometry::Linear {
        weights: vec![0.7, 0.3],
    };
    let oop = mol_model::VirtualSiteGeometry::OutOfPlane {
        weights: [1.689_816_52, -0.344_908_26, -0.344_908_26],
        cross_coefficient: 6.443_790_3,
    };
    // Add a 4th atom to `second` so `oop` has 3 distinct parents.
    let second_res = second.structure.atoms[0].residue.unwrap();
    let second_chain = second.structure.atoms[0].chain;
    let extra = second
        .structure
        .add_atom(
            mol_core::NewAtom::new("H2")
                .with_element("H")
                .with_source_number(4)
                .with_residue(second_res, second_chain)
                .with_mass(mol_core::Mass::new(1.0)),
        )
        .unwrap();
    let mut second_pos = second.frame.as_ref().unwrap().positions().to_vec();
    second_pos.extend_from_slice(&[1.2, 0.2, 0.0]);
    let mut new_frame = mol_core::Frame::with_particle_count(4).unwrap();
    new_frame.set_positions(second_pos).unwrap();
    new_frame.set_cell(second.cell).unwrap();
    new_frame
        .set_time(second.frame.as_ref().unwrap().time())
        .unwrap();
    second.frame = Some(new_frame);
    let pw = second.hamiltonian.pairwise.as_mut().unwrap();
    pw.charges_e.push(0.0);
    pw.type_indexes.push(1);

    first
        .topology
        .add_virtual_site_with_geometry(
            mol_core::AtomId::from_raw(2),
            vec![mol_core::AtomId::from_raw(0), mol_core::AtomId::from_raw(1)],
            linear.clone(),
        )
        .unwrap();
    second
        .topology
        .add_virtual_site_with_geometry(
            mol_core::AtomId::from_raw(2),
            vec![
                mol_core::AtomId::from_raw(0),
                mol_core::AtomId::from_raw(1),
                extra,
            ],
            oop.clone(),
        )
        .unwrap();

    let result =
        SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default()).unwrap();
    assert_eq!(result.system.topology.virtual_sites.len(), 2);
    assert_eq!(
        result.system.topology.virtual_sites[0].atom,
        mol_core::AtomId::from_raw(2)
    );
    assert_eq!(
        result.system.topology.virtual_sites[0].parents,
        vec![mol_core::AtomId::from_raw(0), mol_core::AtomId::from_raw(1)]
    );
    assert_eq!(result.system.topology.virtual_sites[0].geometry, linear);
    assert_eq!(
        result.system.topology.virtual_sites[1].atom,
        mol_core::AtomId::from_raw(5)
    );
    assert_eq!(
        result.system.topology.virtual_sites[1].parents,
        vec![
            mol_core::AtomId::from_raw(3),
            mol_core::AtomId::from_raw(4),
            mol_core::AtomId::from_raw(6),
        ]
    );
    assert_eq!(result.system.topology.virtual_sites[1].geometry, oop);
}

#[test]
fn equal_torsion_tables_are_shared_after_a_merge() {
    let table = |energy: f64| TorsionTable::new(vec![energy; 3], vec![0.1; 3]).unwrap();
    let with_tables = |tables: Vec<TorsionTable>, table: usize, origin: f64| {
        let mut system = system(None, [0.3, 0.32], origin);
        system.hamiltonian.torsion_tables = tables;
        system
            .hamiltonian
            .terms
            .push(PotentialTerm::DihedralTabulated {
                atoms: [atom(0), atom(1), atom(2), atom(0)],
                table,
                scale: 1.0,
                source: "test".to_owned(),
            });
        system
    };
    let first = with_tables(vec![table(1.0), table(2.0)], 1, 0.0);
    let second = with_tables(vec![table(3.0), table(1.0)], 1, 1.0);
    let merged = SystemMerger::merge(&[first.input(), second.input()], &MergeOptions::default())
        .unwrap()
        .system
        .hamiltonian;
    assert_eq!(merged.torsion_tables, [table(1.0), table(2.0), table(3.0)]);
    let used = merged
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralTabulated { table, .. } => Some(*table),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(used, [1, 0]);
}
