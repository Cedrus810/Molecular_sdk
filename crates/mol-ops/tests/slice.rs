#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{
    Angle, AtomId, BondOrder, Cell, ChainId, Frame, Length, Mass, NewAtom, Periodicity, ResidueId,
    Structure, Time,
};
use mol_model::{
    BoundaryCondition, CombinationRule, DihedralKind, ForceSwitch, Hamiltonian, LjParameters,
    LongRangeElectrostatics, NonbondedRules, PairwiseNonbonded, PotentialSwitch, PotentialTerm,
    SimulationSettings, Topology, TorsionTable,
};
use mol_ops::{BoundaryPolicy, SliceInput, SliceOptions, SystemSlicer};

fn atom(index: usize) -> AtomId {
    AtomId::from_raw(u32::try_from(index).unwrap())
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

fn pairwise(topology: &Topology) -> PairwiseNonbonded {
    PairwiseNonbonded {
        charges_e: (0..8).map(|index| index as f64 / 10.0).collect(),
        type_indexes: vec![0, 1, 1, 0, 1, 0, 0, 1],
        type_count: 2,
        lj: (1..4)
            .map(|index| LjParameters::new(Length::new(index as f64 / 10.0), 0.5))
            .collect(),
        excluded: PairwiseNonbonded::excluded_pairs(topology),
        source: "test".to_owned(),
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

fn cell() -> Cell {
    Cell::orthogonal([2.0, 3.0, 4.0], [Periodicity::Periodic; 3]).unwrap()
}

fn complete_fixture() -> (Structure, Topology, Hamiltonian, Frame, Cell) {
    let mut structure = Structure::new();
    let chain_a = structure
        .add_chain("A", Some("author-A".to_owned()))
        .unwrap();
    let chain_b = structure
        .add_chain("B", Some("author-B".to_owned()))
        .unwrap();
    let chain_c = structure
        .add_chain("C", Some("author-C".to_owned()))
        .unwrap();
    let residue_10 = structure
        .add_residue("MOL", Some(10), Some(chain_a))
        .unwrap();
    let residue_20 = structure
        .add_residue("MOL", Some(20), Some(chain_a))
        .unwrap();
    let residue_30 = structure
        .add_residue("ION", Some(30), Some(chain_b))
        .unwrap();
    let residue_40 = structure
        .add_residue("MOL", Some(40), Some(chain_c))
        .unwrap();

    for (index, name, element, residue, chain) in [
        (0, "C1", "C", residue_10, chain_a),
        (1, "H1", "H", residue_10, chain_a),
        (2, "O1", "O", residue_10, chain_a),
        (3, "H2", "H", residue_20, chain_a),
        (4, "N1", "N", residue_30, chain_b),
        (5, "C2", "C", residue_30, chain_b),
        (6, "X1", "X", residue_30, chain_b),
        (7, "Z1", "Z", residue_40, chain_c),
    ] {
        structure
            .add_atom(
                NewAtom::new(name)
                    .with_element(element)
                    .with_source_number(101 + index)
                    .with_residue(residue, Some(chain))
                    .with_formal_charge(index as f64 / 10.0)
                    .with_mass(Mass::new(if index == 6 {
                        0.0
                    } else {
                        12.0 + index as f64
                    })),
            )
            .unwrap();
    }
    for (first, second, order) in [
        (0, 1, BondOrder::Single),
        (1, 2, BondOrder::Double),
        (2, 3, BondOrder::Single),
        (4, 5, BondOrder::Triple),
    ] {
        structure
            .add_bond(atom(first), atom(second), order)
            .unwrap();
    }

    let mut topology = Topology::new();
    for (first, second) in [(0, 1), (1, 2), (2, 3), (4, 5)] {
        topology.add_bond(atom(first), atom(second)).unwrap();
    }
    topology.add_angle([atom(0), atom(1), atom(2)]).unwrap();
    topology.add_angle([atom(1), atom(2), atom(3)]).unwrap();
    topology
        .add_dihedral([atom(0), atom(1), atom(2), atom(3)], DihedralKind::Proper)
        .unwrap();
    topology.add_exclusion(atom(0), atom(2)).unwrap();
    topology.add_exclusion(atom(1), atom(3)).unwrap();
    topology
        .add_exception_with_parameters(
            atom(0),
            atom(3),
            0.25,
            0.75,
            Some(0.125),
            Some(Length::new(0.31)),
            Some(0.08),
        )
        .unwrap();
    topology
        .add_constraint(atom(4), atom(5), Length::new(0.15))
        .unwrap();
    topology
        .add_virtual_site(atom(6), vec![atom(4), atom(5)])
        .unwrap();

    let hamiltonian = Hamiltonian {
        cmap_grids: Vec::new(),
        torsion_tables: Vec::new(),
        terms: vec![
            PotentialTerm::BondHarmonic {
                atoms: [atom(0), atom(1)],
                force_constant_kj_per_mol_nm2: 1000.0,
                equilibrium: Length::new(0.10),
                source: "bond-0-1".to_owned(),
            },
            PotentialTerm::AngleHarmonic {
                atoms: [atom(0), atom(1), atom(2)],
                force_constant_kj_per_mol_rad2: 25.0,
                equilibrium: Angle::new(1.8),
                source: "angle-0-1-2".to_owned(),
            },
            PotentialTerm::DihedralPeriodic {
                atoms: [atom(0), atom(1), atom(2), atom(3)],
                kind: DihedralKind::Proper,
                force_constant_kj_per_mol: 2.5,
                periodicity: 3,
                phase: Angle::new(0.7),
                source: "dihedral-0-1-2-3".to_owned(),
            },
            PotentialTerm::NonbondedLj126 {
                atoms: [atom(0), atom(3)],
                sigma: Length::new(0.32),
                epsilon_kj_per_mol: 0.8,
                source: "lj-0-3".to_owned(),
            },
            PotentialTerm::NonbondedCoulomb {
                atoms: [atom(1), atom(3)],
                charge_product_e2: -0.25,
                source: "coulomb-1-3".to_owned(),
            },
        ],
        pairwise: None,
        nonbonded: nonbonded_rules(),
        settings: settings(),
    };

    let positions = (0..24).map(|index| index as f64 / 10.0).collect();
    let mut frame = Frame::new(positions).unwrap();
    frame
        .set_velocities(Some((0..24).map(|index| index as f64 / 20.0).collect()))
        .unwrap();
    frame
        .set_forces(Some((0..24).map(|index| index as f64 / 30.0).collect()))
        .unwrap();
    frame.set_step(Some(42));
    frame.set_time(Some(Time::new(1.25))).unwrap();
    frame.set_cell(Some(cell())).unwrap();

    (structure, topology, hamiltonian, frame, cell())
}

fn input<'a>(
    structure: &'a Structure,
    topology: &'a Topology,
    hamiltonian: &'a Hamiltonian,
    frame: Option<&'a Frame>,
    cell: Option<Cell>,
) -> SliceInput<'a> {
    SliceInput {
        structure,
        topology,
        hamiltonian,
        frame,
        cell,
    }
}

#[test]
fn ordered_subset_preserves_metadata_terms_and_frame_data() {
    let (structure, topology, hamiltonian, frame, cell) = complete_fixture();
    let original_structure = structure.clone();
    let original_topology = topology.clone();
    let original_hamiltonian = hamiltonian.clone();
    let original_frame = frame.clone();
    let selected = [
        atom(3),
        atom(2),
        atom(1),
        atom(0),
        atom(5),
        atom(4),
        atom(6),
    ];

    let result = SystemSlicer::slice(
        &input(
            &structure,
            &topology,
            &hamiltonian,
            Some(&frame),
            Some(cell),
        ),
        &selected,
        SliceOptions::default(),
    )
    .unwrap();

    assert_eq!(
        result.report.mappings.old_to_new_atoms,
        vec![
            Some(atom(3)),
            Some(atom(2)),
            Some(atom(1)),
            Some(atom(0)),
            Some(atom(5)),
            Some(atom(4)),
            Some(atom(6)),
            None,
        ]
    );
    assert_eq!(result.report.mappings.new_to_old_atoms, selected);
    assert_eq!(
        result.report.mappings.old_to_new_residues,
        vec![
            Some(ResidueId::from_raw(0)),
            Some(ResidueId::from_raw(1)),
            Some(ResidueId::from_raw(2)),
            None
        ]
    );
    assert_eq!(
        result.report.mappings.new_to_old_residues,
        vec![
            ResidueId::from_raw(0),
            ResidueId::from_raw(1),
            ResidueId::from_raw(2)
        ]
    );
    assert_eq!(
        result.report.mappings.old_to_new_chains,
        vec![Some(ChainId::from_raw(0)), Some(ChainId::from_raw(1)), None]
    );
    assert_eq!(
        result.report.mappings.new_to_old_chains,
        vec![ChainId::from_raw(0), ChainId::from_raw(1)]
    );
    assert_eq!(result.report.dropped, Default::default());

    let sliced = &result.system;
    assert_eq!(sliced.structure.atoms.len(), 7);
    assert_eq!(sliced.structure.atoms[0].name, "H2");
    assert_eq!(sliced.structure.atoms[0].source_number, Some(104));
    assert_eq!(sliced.structure.atoms[0].formal_charge, Some(0.3));
    assert_eq!(sliced.structure.atoms[0].mass, Some(Mass::new(15.0)));
    assert_eq!(sliced.structure.bonds[0].first, atom(3));
    assert_eq!(sliced.structure.bonds[0].second, atom(2));
    assert_eq!(sliced.structure.bonds[0].order, BondOrder::Single);
    assert_eq!(sliced.topology.bonds[0].atoms, [atom(3), atom(2)]);
    assert_eq!(sliced.topology.angles[0].atoms, [atom(3), atom(2), atom(1)]);
    assert_eq!(
        sliced.topology.dihedrals[0].atoms,
        [atom(3), atom(2), atom(1), atom(0)]
    );
    assert_eq!(sliced.topology.exceptions[0].charge_product_e2, Some(0.125));
    assert_eq!(
        sliced.topology.exceptions[0].lj_sigma,
        Some(Length::new(0.31))
    );
    assert_eq!(sliced.topology.virtual_sites[0].atom, atom(6));
    assert_eq!(
        sliced.topology.virtual_sites[0].parents,
        vec![atom(5), atom(4)]
    );

    assert_eq!(
        sliced.hamiltonian.terms[0],
        PotentialTerm::BondHarmonic {
            atoms: [atom(3), atom(2)],
            force_constant_kj_per_mol_nm2: 1000.0,
            equilibrium: Length::new(0.10),
            source: "bond-0-1".to_owned(),
        }
    );
    assert_eq!(sliced.hamiltonian.nonbonded, hamiltonian.nonbonded);
    assert_eq!(sliced.hamiltonian.settings, hamiltonian.settings);
    assert_eq!(sliced.cell, Some(cell));

    let sliced_frame = sliced.frame.as_ref().unwrap();
    assert_eq!(sliced_frame.particle_count(), 7);
    assert_eq!(&sliced_frame.positions()[..3], &frame.positions()[9..12]);
    assert_eq!(
        &sliced_frame.velocities().unwrap()[..3],
        &frame.velocities().unwrap()[9..12]
    );
    assert_eq!(
        &sliced_frame.forces().unwrap()[..3],
        &frame.forces().unwrap()[9..12]
    );
    assert_eq!(sliced_frame.step(), Some(42));
    assert_eq!(sliced_frame.time(), frame.time());
    assert_eq!(sliced_frame.cell(), frame.cell());

    assert_eq!(structure, original_structure);
    assert_eq!(topology, original_topology);
    assert_eq!(hamiltonian, original_hamiltonian);
    assert_eq!(frame, original_frame);
}

fn crossing_fixture() -> (Structure, Topology, Hamiltonian) {
    let mut structure = Structure::new();
    for index in 0..4 {
        structure
            .add_atom(NewAtom::new(format!("A{index}")))
            .unwrap();
    }
    structure
        .add_bond(atom(0), atom(3), BondOrder::Single)
        .unwrap();

    let mut topology = Topology::new();
    topology.add_bond(atom(0), atom(3)).unwrap();
    topology.add_angle([atom(0), atom(1), atom(3)]).unwrap();
    topology
        .add_dihedral([atom(0), atom(1), atom(2), atom(3)], DihedralKind::Proper)
        .unwrap();
    topology.add_exclusion(atom(0), atom(3)).unwrap();
    topology
        .add_exception_with_parameters(
            atom(1),
            atom(3),
            0.5,
            0.75,
            Some(0.125),
            Some(Length::new(0.31)),
            Some(0.08),
        )
        .unwrap();
    topology
        .add_constraint(atom(0), atom(3), Length::new(0.15))
        .unwrap();

    let hamiltonian = Hamiltonian {
        cmap_grids: Vec::new(),
        torsion_tables: Vec::new(),
        terms: vec![
            PotentialTerm::BondHarmonic {
                atoms: [atom(0), atom(3)],
                force_constant_kj_per_mol_nm2: 100.0,
                equilibrium: Length::new(0.1),
                source: "bond".to_owned(),
            },
            PotentialTerm::AngleHarmonic {
                atoms: [atom(0), atom(1), atom(3)],
                force_constant_kj_per_mol_rad2: 10.0,
                equilibrium: Angle::new(1.5),
                source: "angle".to_owned(),
            },
            PotentialTerm::DihedralPeriodic {
                atoms: [atom(0), atom(1), atom(2), atom(3)],
                kind: DihedralKind::Proper,
                force_constant_kj_per_mol: 1.0,
                periodicity: 2,
                phase: Angle::new(0.0),
                source: "dihedral".to_owned(),
            },
            PotentialTerm::NonbondedLj126 {
                atoms: [atom(0), atom(3)],
                sigma: Length::new(0.32),
                epsilon_kj_per_mol: 0.8,
                source: "lj".to_owned(),
            },
            PotentialTerm::NonbondedCoulomb {
                atoms: [atom(0), atom(3)],
                charge_product_e2: 0.25,
                source: "coulomb".to_owned(),
            },
        ],
        pairwise: None,
        nonbonded: nonbonded_rules(),
        settings: settings(),
    };
    (structure, topology, hamiltonian)
}

#[test]
fn drop_crossing_terms_reports_every_dropped_category() {
    let (structure, topology, hamiltonian) = crossing_fixture();
    let result = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &[atom(0), atom(1), atom(2)],
        SliceOptions {
            boundary: BoundaryPolicy::DropCrossingTerms,
        },
    )
    .unwrap();

    assert_eq!(result.report.dropped.structure_bonds, 1);
    assert_eq!(result.report.dropped.bonds, 1);
    assert_eq!(result.report.dropped.angles, 1);
    assert_eq!(result.report.dropped.dihedrals, 1);
    assert_eq!(result.report.dropped.exclusions, 1);
    assert_eq!(result.report.dropped.exceptions, 1);
    assert_eq!(result.report.dropped.constraints, 1);
    assert_eq!(result.report.dropped.bond_terms, 1);
    assert_eq!(result.report.dropped.angle_terms, 1);
    assert_eq!(result.report.dropped.dihedral_terms, 1);
    assert_eq!(result.report.dropped.lj_terms, 1);
    assert_eq!(result.report.dropped.coulomb_terms, 1);
    assert!(result.system.structure.bonds.is_empty());
    assert!(result.system.topology.bonds.is_empty());
    assert!(result.system.topology.angles.is_empty());
    assert!(result.system.topology.dihedrals.is_empty());
    assert!(result.system.topology.exclusions.is_empty());
    assert!(result.system.topology.exceptions.is_empty());
    assert!(result.system.topology.constraints.is_empty());
    assert!(result.system.hamiltonian.terms.is_empty());
}

#[test]
fn terms_wholly_outside_the_selection_are_dropped_without_a_boundary_error() {
    let (structure, topology, hamiltonian, frame, cell) = complete_fixture();
    let result = SystemSlicer::slice(
        &input(
            &structure,
            &topology,
            &hamiltonian,
            Some(&frame),
            Some(cell),
        ),
        &[atom(0), atom(1), atom(2), atom(3)],
        SliceOptions::default(),
    )
    .unwrap();

    assert_eq!(result.report.dropped.structure_bonds, 1);
    assert_eq!(result.report.dropped.bonds, 1);
    assert_eq!(result.report.dropped.constraints, 1);
    assert_eq!(result.report.dropped.virtual_sites, 1);
    assert_eq!(result.report.dropped.angles, 0);
    assert_eq!(result.report.dropped.dihedrals, 0);
    assert_eq!(result.report.dropped.bond_terms, 0);
    assert_eq!(result.system.structure.atoms.len(), 4);
    assert_eq!(result.system.topology.bonds.len(), 3);
    assert_eq!(result.system.topology.constraints.len(), 0);
    assert_eq!(result.system.topology.virtual_sites.len(), 0);
    assert_eq!(result.system.hamiltonian.terms.len(), 5);
}

#[test]
fn require_complete_rejects_crossing_terms_before_returning_a_system() {
    let (mut structure, mut topology, mut hamiltonian) = crossing_fixture();
    let selected = [atom(0), atom(1), atom(2)];
    let options = SliceOptions::default();

    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("structure bond"));

    structure.bonds.clear();
    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("topology bond"));

    topology.bonds.clear();
    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("angle"));

    topology.angles.clear();
    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("dihedral"));

    topology.dihedrals.clear();
    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("constraint"));

    topology.constraints.clear();
    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("bond potential"));

    hamiltonian.terms.remove(0);
    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("angle potential"));

    hamiltonian.terms.remove(0);
    let error = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap_err();
    assert!(error.to_string().contains("dihedral potential"));

    hamiltonian.terms.remove(0);
    let result = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selected,
        options,
    )
    .unwrap();
    assert_eq!(result.report.dropped.exclusions, 1);
    assert_eq!(result.report.dropped.exceptions, 1);
    assert_eq!(result.report.dropped.lj_terms, 1);
    assert_eq!(result.report.dropped.coulomb_terms, 1);
    assert!(result.system.hamiltonian.terms.is_empty());
}

#[test]
fn virtual_sites_require_all_parents_and_unselected_sites_are_counted() {
    let mut structure = Structure::new();
    for index in 0..3 {
        structure
            .add_atom(NewAtom::new(format!("A{index}")))
            .unwrap();
    }
    let mut topology = Topology::new();
    topology
        .add_virtual_site(atom(2), vec![atom(0), atom(1)])
        .unwrap();
    let hamiltonian = Hamiltonian {
        terms: Vec::new(),
        cmap_grids: Vec::new(),
        torsion_tables: Vec::new(),
        pairwise: None,
        nonbonded: nonbonded_rules(),
        settings: settings(),
    };
    let input = input(&structure, &topology, &hamiltonian, None, None);

    let error = SystemSlicer::slice(
        &input,
        &[atom(2)],
        SliceOptions {
            boundary: BoundaryPolicy::DropCrossingTerms,
        },
    )
    .unwrap_err();
    assert!(error.to_string().contains("virtual site"));

    let dropped = SystemSlicer::slice(
        &input,
        &[atom(0), atom(1)],
        SliceOptions {
            boundary: BoundaryPolicy::DropCrossingTerms,
        },
    )
    .unwrap();
    assert_eq!(dropped.report.dropped.virtual_sites, 1);
    assert!(dropped.system.topology.virtual_sites.is_empty());

    let kept = SystemSlicer::slice(
        &input,
        &[atom(2), atom(0), atom(1)],
        SliceOptions::default(),
    )
    .unwrap();
    assert_eq!(kept.system.topology.virtual_sites[0].atom, atom(0));
    assert_eq!(
        kept.system.topology.virtual_sites[0].parents,
        vec![atom(1), atom(2)]
    );
}

#[test]
fn invalid_selection_frame_and_input_state_are_rejected() {
    let (structure, topology, hamiltonian, frame, cell) = complete_fixture();
    let slice_input = input(
        &structure,
        &topology,
        &hamiltonian,
        Some(&frame),
        Some(cell),
    );

    assert!(
        SystemSlicer::slice(&slice_input, &[atom(0), atom(0)], SliceOptions::default()).is_err()
    );
    assert!(SystemSlicer::slice(
        &slice_input,
        &[AtomId::from_raw(99)],
        SliceOptions::default()
    )
    .is_err());

    let short_frame = Frame::with_particle_count(3).unwrap();
    assert!(SystemSlicer::slice(
        &input(
            &structure,
            &topology,
            &hamiltonian,
            Some(&short_frame),
            Some(cell),
        ),
        &[atom(0)],
        SliceOptions::default(),
    )
    .is_err());

    let mut invalid_structure = structure.clone();
    invalid_structure.atoms[0].id = AtomId::from_raw(99);
    assert!(SystemSlicer::slice(
        &input(&invalid_structure, &topology, &hamiltonian, None, None,),
        &[atom(0)],
        SliceOptions::default(),
    )
    .is_err());

    let invalid_cell = Cell {
        vectors: [[0.0; 3]; 3],
        periodicity: [Periodicity::Periodic; 3],
    };
    assert!(SystemSlicer::slice(
        &input(
            &structure,
            &topology,
            &hamiltonian,
            None,
            Some(invalid_cell)
        ),
        &[
            atom(0),
            atom(1),
            atom(2),
            atom(3),
            atom(4),
            atom(5),
            atom(6),
            atom(7)
        ],
        SliceOptions::default(),
    )
    .is_err());
}

#[test]
fn empty_selection_produces_an_empty_valid_system_and_reports_all_terms() {
    let (structure, topology, hamiltonian, frame, cell) = complete_fixture();
    let result = SystemSlicer::slice(
        &input(
            &structure,
            &topology,
            &hamiltonian,
            Some(&frame),
            Some(cell),
        ),
        &[],
        SliceOptions::default(),
    )
    .unwrap();

    assert!(result.system.structure.atoms.is_empty());
    assert!(result.system.structure.residues.is_empty());
    assert!(result.system.structure.chains.is_empty());
    assert!(result.system.topology.bonds.is_empty());
    assert!(result.system.hamiltonian.terms.is_empty());
    assert_eq!(result.system.frame.as_ref().unwrap().particle_count(), 0);
    assert_eq!(result.system.frame.as_ref().unwrap().step(), Some(42));
    assert_eq!(result.system.cell, Some(cell));
    assert!(result
        .report
        .mappings
        .old_to_new_atoms
        .iter()
        .all(Option::is_none));
    assert!(result.report.mappings.new_to_old_atoms.is_empty());
    assert_eq!(result.report.dropped.structure_bonds, 4);
    assert_eq!(result.report.dropped.bonds, 4);
    assert_eq!(result.report.dropped.angles, 2);
    assert_eq!(result.report.dropped.dihedrals, 1);
    assert_eq!(result.report.dropped.exclusions, 2);
    assert_eq!(result.report.dropped.exceptions, 1);
    assert_eq!(result.report.dropped.constraints, 1);
    assert_eq!(result.report.dropped.virtual_sites, 1);
    assert_eq!(result.report.dropped.bond_terms, 1);
    assert_eq!(result.report.dropped.angle_terms, 1);
    assert_eq!(result.report.dropped.dihedral_terms, 1);
    assert_eq!(result.report.dropped.lj_terms, 1);
    assert_eq!(result.report.dropped.coulomb_terms, 1);
}

#[test]
fn slice_report_round_trips_through_json() {
    let (structure, topology, hamiltonian, frame, cell) = complete_fixture();
    let result = SystemSlicer::slice(
        &input(
            &structure,
            &topology,
            &hamiltonian,
            Some(&frame),
            Some(cell),
        ),
        &[atom(3), atom(2), atom(1), atom(0)],
        SliceOptions::default(),
    )
    .unwrap();
    let json = serde_json::to_string(&result.report).unwrap();
    let decoded: mol_ops::SliceReport = serde_json::from_str(&json).unwrap();
    assert_eq!(decoded, result.report);
}

#[test]
fn permutation_followed_by_inverse_restores_the_complete_system() {
    let (structure, topology, mut hamiltonian, frame, cell) = complete_fixture();
    hamiltonian.pairwise = Some(pairwise(&topology));
    let original = mol_ops::SlicedSystem {
        structure: structure.clone(),
        topology: topology.clone(),
        hamiltonian: hamiltonian.clone(),
        cell: Some(cell),
        frame: Some(frame.clone()),
    };
    let permutation = [
        atom(7),
        atom(5),
        atom(3),
        atom(1),
        atom(0),
        atom(2),
        atom(4),
        atom(6),
    ];

    let first = SystemSlicer::slice(
        &input(
            &structure,
            &topology,
            &hamiltonian,
            Some(&frame),
            Some(cell),
        ),
        &permutation,
        SliceOptions::default(),
    )
    .unwrap();
    assert_eq!(first.report.dropped, Default::default());

    let mut inverse = Vec::with_capacity(permutation.len());
    for old_index in 0..permutation.len() {
        let new_index = permutation
            .iter()
            .position(|old| old.index() == old_index)
            .unwrap();
        inverse.push(atom(new_index));
    }
    let second = SystemSlicer::slice(
        &input(
            &first.system.structure,
            &first.system.topology,
            &first.system.hamiltonian,
            first.system.frame.as_ref(),
            first.system.cell,
        ),
        &inverse,
        SliceOptions::default(),
    )
    .unwrap();

    assert_eq!(second.report.dropped, Default::default());
    assert_eq!(second.system, original);
}

#[test]
fn pairwise_parameters_follow_the_selected_atoms() {
    let (structure, topology, mut hamiltonian, _, _) = complete_fixture();
    hamiltonian.pairwise = Some(pairwise(&topology));
    let selection = [atom(3), atom(2), atom(1), atom(0)];
    let result = SystemSlicer::slice(
        &input(&structure, &topology, &hamiltonian, None, None),
        &selection,
        SliceOptions::default(),
    )
    .unwrap();
    let sliced = result.system.hamiltonian.pairwise.unwrap();
    assert_eq!(result.report.dropped.pairwise_atoms, 4);
    assert_eq!(sliced.charges_e, [0.3, 0.2, 0.1, 0.0]);
    assert_eq!(sliced.type_indexes, [0, 1, 1, 0]);
    assert_eq!(sliced.lj, pairwise(&topology).lj);
    assert_eq!(
        sliced.excluded,
        PairwiseNonbonded::excluded_pairs(&result.system.topology)
    );
    assert_eq!(sliced.excluded.len(), 3);
}

#[test]
fn ryckaert_bellemans_dihedrals_and_restraints_follow_their_atoms() {
    let (structure, topology, mut hamiltonian, frame, cell) = complete_fixture();
    let torsion = |atoms: [usize; 4]| PotentialTerm::DihedralRyckaertBellemans {
        atoms: atoms.map(atom),
        coefficients_kj_per_mol: [1.0, 2.0, 3.0, 4.0, 5.0, 6.0],
        source: "test".to_owned(),
    };
    let restraint = |index: usize| PotentialTerm::PositionRestraint {
        atoms: [atom(index)],
        force_constants_kj_per_mol_nm2: [1.0, 2.0, 3.0],
        reference_nm: [0.1, 0.2, 0.3],
        source: "test".to_owned(),
    };
    hamiltonian.terms = vec![torsion([0, 1, 2, 3]), restraint(1), restraint(7)];
    let input = input(
        &structure,
        &topology,
        &hamiltonian,
        Some(&frame),
        Some(cell),
    );
    let options = SliceOptions {
        boundary: BoundaryPolicy::DropCrossingTerms,
    };
    let kept = SystemSlicer::slice(&input, &[3, 2, 1, 0].map(atom), options).unwrap();
    assert_eq!(
        kept.system.hamiltonian.terms,
        [torsion([3, 2, 1, 0]), restraint(2)]
    );
    assert_eq!(kept.report.dropped.position_restraint_terms, 1);
    let cut = SystemSlicer::slice(&input, &[1, 2].map(atom), options).unwrap();
    assert_eq!(cut.system.hamiltonian.terms, [restraint(0)]);
    assert_eq!(cut.report.dropped.dihedral_terms, 1);
}

#[test]
fn slices_keep_only_the_torsion_tables_in_use() {
    let (structure, topology, mut hamiltonian, frame, cell) = complete_fixture();
    let table = |energy: f64| TorsionTable::new(vec![energy; 3], vec![0.1; 3]).unwrap();
    let torsion = |atoms: [usize; 4], table: usize| PotentialTerm::DihedralTabulated {
        atoms: atoms.map(atom),
        table,
        scale: 2.0,
        source: "test".to_owned(),
    };
    hamiltonian.torsion_tables = vec![table(0.0), table(1.0), table(2.0)];
    hamiltonian.terms = vec![torsion([0, 1, 2, 3], 2), torsion([4, 5, 6, 7], 0)];
    let input = input(
        &structure,
        &topology,
        &hamiltonian,
        Some(&frame),
        Some(cell),
    );
    let options = SliceOptions {
        boundary: BoundaryPolicy::DropCrossingTerms,
    };
    let sliced = SystemSlicer::slice(&input, &[3, 2, 1, 0].map(atom), options).unwrap();
    assert_eq!(sliced.system.hamiltonian.terms, [torsion([3, 2, 1, 0], 0)]);
    assert_eq!(sliced.system.hamiltonian.torsion_tables, [table(2.0)]);
    assert_eq!(sliced.report.dropped.dihedral_terms, 1);
}
