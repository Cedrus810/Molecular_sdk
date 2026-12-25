#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::fs;
use std::path::{Path, PathBuf};

use mol_core::{Angle, AtomId, Cell, Frame, Periodicity};
use mol_io::{
    AmberInpcrdReader, AmberInpcrdWriter, AmberReadOptions, AmberSystemReader, AmberSystemWriter,
    AmberTopologyReader, AmberTopologyWriter,
};
use mol_model::{BoundaryCondition, DihedralKind, PotentialTerm};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/amber")
        .join(name)
}

fn read_topology() -> mol_io::AmberTopology {
    AmberTopologyReader::read_path(fixture("chain.prmtop"), AmberReadOptions::default()).unwrap()
}

fn count_terms(
    topology: &mol_io::AmberTopology,
    predicate: impl Fn(&PotentialTerm) -> bool,
) -> usize {
    topology
        .hamiltonian
        .terms
        .iter()
        .filter(|term| predicate(term))
        .count()
}

#[test]
fn reads_prmtop_and_converts_units_and_packed_indexes() {
    let topology = read_topology();
    assert_eq!(topology.structure.atoms.len(), 4);
    assert_eq!(topology.structure.residues.len(), 1);
    assert_eq!(topology.structure.chains.len(), 1);
    assert_eq!(topology.structure.atoms[0].name, "C1");
    assert_eq!(topology.structure.atoms[0].element.as_deref(), Some("C"));
    assert_eq!(topology.structure.atoms[3].element.as_deref(), Some("H"));
    assert_eq!(topology.structure.atoms[0].mass.unwrap().as_da(), 12.011);
    assert_eq!(topology.atom_types, vec!["C", "C", "C", "H"]);
    assert_eq!(topology.nonbonded_type_indexes, vec![0, 0, 0, 1]);

    assert_eq!(topology.structure.bonds.len(), 3);
    assert_eq!(topology.topology.bonds.len(), 3);
    assert_eq!(topology.topology.angles.len(), 2);
    assert_eq!(topology.topology.dihedrals.len(), 1);
    assert_eq!(topology.topology.dihedrals[0].kind, DihedralKind::Proper);
    assert_eq!(topology.topology.exclusions.len(), 5);
    assert_eq!(topology.topology.exceptions.len(), 1);

    let exception = &topology.topology.exceptions[0];
    assert_eq!(exception.first, AtomId::from_raw(0));
    assert_eq!(exception.second, AtomId::from_raw(3));
    assert!((exception.charge_scale - 1.0 / 1.2).abs() < 1.0e-15);
    assert_eq!(exception.lj_scale, 0.5);
    assert!(exception.lj_sigma.is_some());
    assert!(exception.lj_epsilon_kj_per_mol.is_some());

    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::BondHarmonic { .. }
        )),
        3
    );
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::AngleHarmonic { .. }
        )),
        2
    );
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::DihedralPeriodic { .. }
        )),
        1
    );
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::NonbondedLj126 { .. }
        )),
        1
    );
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::NonbondedCoulomb { .. }
        )),
        1
    );

    let bond = topology
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::BondHarmonic {
                atoms,
                force_constant_kj_per_mol_nm2,
                equilibrium,
                ..
            } if *atoms == [AtomId::from_raw(0), AtomId::from_raw(1)] => {
                Some((*force_constant_kj_per_mol_nm2, *equilibrium))
            }
            _ => None,
        })
        .unwrap();
    assert!((bond.0 - 2.0 * 300.0 * 418.4).abs() < 1.0e-10);
    assert!((bond.1.as_nm() - 0.154).abs() < 1.0e-14);

    let dihedral = topology
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::DihedralPeriodic {
                force_constant_kj_per_mol,
                periodicity,
                phase,
                ..
            } => Some((*force_constant_kj_per_mol, *periodicity, *phase)),
            _ => None,
        })
        .unwrap();
    assert!((dihedral.0 - 2.0 * 4.184).abs() < 1.0e-14);
    assert_eq!(dihedral.1, 3);
    assert!((dihedral.2.as_rad() - std::f64::consts::PI).abs() < 1.0e-7);

    assert_eq!(topology.cell.unwrap().vectors[0], [2.0, 0.0, 0.0]);
    assert_eq!(
        topology.hamiltonian.settings.boundary,
        BoundaryCondition::Periodic
    );
}

#[test]
fn reads_inpcrd_coordinates_velocities_time_and_box() {
    let coordinates = AmberInpcrdReader::read_path(
        fixture("chain.inpcrd"),
        Some(4),
        AmberReadOptions::default(),
    )
    .unwrap();
    assert_eq!(coordinates.title, "AMBER M05 chain fixture");
    assert_eq!(coordinates.frame.particle_count(), 4);
    assert_eq!(coordinates.frame.time().unwrap().as_ps(), 0.5);
    let expected_positions = [
        0.0, 0.0, 0.0, 0.154, 0.0, 0.0, 0.22, 0.12, 0.0, 0.28, 0.18, 0.05,
    ];
    for (actual, expected) in coordinates.frame.positions().iter().zip(expected_positions) {
        assert!((actual - expected).abs() < 1.0e-14);
    }
    let velocities = coordinates.frame.velocities().unwrap();
    assert!((velocities[0] - 0.001 * 20.455 * 0.1).abs() < 1.0e-14);
    assert!((velocities[3] - (-0.001) * 20.455 * 0.1).abs() < 1.0e-14);
    let cell = coordinates.frame.cell().unwrap();
    assert_eq!(
        cell.vectors,
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]]
    );
}

#[test]
fn system_reader_checks_atom_counts_and_box_agreement() {
    let system = AmberSystemReader::read_paths(
        fixture("chain.prmtop"),
        fixture("chain.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    assert_eq!(system.topology.structure.atoms.len(), 4);
    assert_eq!(system.coordinates.frame.particle_count(), 4);

    let temp = tempfile::tempdir().unwrap();
    let bad_coordinates = temp.path().join("bad.inpcrd");
    fs::write(
        &bad_coordinates,
        concat!(
            "bad count\n",
            "    3  0.5000000\n",
            "   0.0000000   0.0000000   0.0000000   1.5400000   0.0000000   0.0000000\n",
            "   2.2000000   1.2000000   0.0000000\n",
        ),
    )
    .unwrap();
    assert!(AmberSystemReader::read_paths(
        fixture("chain.prmtop"),
        bad_coordinates,
        AmberReadOptions::default()
    )
    .is_err());

    let bad_box = temp.path().join("bad-box.inpcrd");
    fs::write(
        &bad_box,
        concat!(
            "bad box\n",
            "    4  0.5000000\n",
            "   0.0000000   0.0000000   0.0000000   1.5400000   0.0000000   0.0000000\n",
            "   2.2000000   1.2000000   0.0000000   2.8000000   1.8000000   0.5000000\n",
            "  21.0000000  20.0000000  20.0000000  90.0000000  90.0000000  90.0000000\n",
        ),
    )
    .unwrap();
    assert!(AmberSystemReader::read_paths(
        fixture("chain.prmtop"),
        bad_box,
        AmberReadOptions::default()
    )
    .is_err());
}

#[test]
fn rejects_old_style_malformed_and_out_of_bounds_inputs() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("bad.prmtop");
    fs::write(&path, "old style topology\n").unwrap();
    assert!(AmberTopologyReader::read_path(&path, AmberReadOptions::default()).is_err());

    let fixture = fs::read_to_string(fixture("chain.prmtop")).unwrap();
    let out_of_bounds = fixture.replace("       6       9       2\n", "       6      12       2\n");
    assert_ne!(out_of_bounds, fixture);
    fs::write(&path, out_of_bounds).unwrap();
    assert!(AmberTopologyReader::read_path(&path, AmberReadOptions::default()).is_err());

    fs::write(
        &path,
        fixture.replace("  1.35168820E+06", " -1.35168820E+06"),
    )
    .unwrap();
    assert!(AmberTopologyReader::read_path(&path, AmberReadOptions::default()).is_err());

    fs::write(
        &path,
        fixture.replace("  1.20000000E+00", "  0.00000000E+00"),
    )
    .unwrap();
    assert!(AmberTopologyReader::read_path(&path, AmberReadOptions::default()).is_err());

    let negative_periodicity = fixture.replace(
        "  3.00000000E+00\n%FLAG DIHEDRAL_PHASE",
        " -3.00000000E+00\n%FLAG DIHEDRAL_PHASE",
    );
    assert_ne!(negative_periodicity, fixture);
    fs::write(&path, negative_periodicity).unwrap();
    assert!(AmberTopologyReader::read_path(&path, AmberReadOptions::default()).is_err());

    let bad_coordinates = temp.path().join("bad.inpcrd");
    fs::write(
        &bad_coordinates,
        "title\n    2  0.5\n   0.0000000   0.0000000   0.0000000\n",
    )
    .unwrap();
    assert!(
        AmberInpcrdReader::read_path(&bad_coordinates, Some(2), AmberReadOptions::default())
            .is_err()
    );
}

#[test]
fn enforces_input_atom_term_and_pair_caps() {
    let options = AmberReadOptions {
        max_atoms: 3,
        ..AmberReadOptions::default()
    };
    assert!(AmberTopologyReader::read_path(fixture("chain.prmtop"), options).is_err());

    let options = AmberReadOptions {
        max_terms: 1,
        ..AmberReadOptions::default()
    };
    assert!(AmberTopologyReader::read_path(fixture("chain.prmtop"), options).is_err());

    let options = AmberReadOptions {
        max_nonbonded_pairs: 0,
        ..AmberReadOptions::default()
    };
    assert!(AmberTopologyReader::read_path(fixture("chain.prmtop"), options).is_err());

    let options = AmberReadOptions {
        max_input_bytes: 1,
        ..AmberReadOptions::default()
    };
    assert!(AmberInpcrdReader::read_path(fixture("chain.inpcrd"), Some(4), options).is_err());
}

#[test]
fn lj_coefficients_convert_to_expected_sigma_and_epsilon() {
    let topology = read_topology();
    let lj = topology
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::NonbondedLj126 {
                sigma,
                epsilon_kj_per_mol,
                ..
            } => Some((*sigma, *epsilon_kj_per_mol)),
            _ => None,
        })
        .unwrap();
    assert!((lj.0.as_nm() - 0.29).abs() < 1.0e-6);
    assert!((lj.1 - 0.05 * 4.184 * 0.5).abs() < 1.0e-5);
}

#[test]
fn validates_harmonic_angle_units_and_charge_scaling() {
    let topology = read_topology();
    let angle = topology
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::AngleHarmonic {
                atoms,
                force_constant_kj_per_mol_rad2,
                equilibrium,
                ..
            } if *atoms
                == [
                    AtomId::from_raw(0),
                    AtomId::from_raw(1),
                    AtomId::from_raw(2),
                ] =>
            {
                Some((*force_constant_kj_per_mol_rad2, *equilibrium))
            }
            _ => None,
        })
        .unwrap();
    assert!((angle.0 - 2.0 * 50.0 * 4.184).abs() < 1.0e-12);
    assert_eq!(angle.1, Angle::new(1.91));

    let coulomb = topology
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::NonbondedCoulomb {
                charge_product_e2, ..
            } => Some(*charge_product_e2),
            _ => None,
        })
        .unwrap();
    let expected = (-0.1) * 0.1 / 1.2;
    assert!((coulomb - expected).abs() < 1.0e-14);
}

#[test]
fn system_writer_round_trips_the_declared_subset() {
    let system = AmberSystemReader::read_paths(
        fixture("chain.prmtop"),
        fixture("chain.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    let temp = tempfile::tempdir().unwrap();
    let topology_path = temp.path().join("roundtrip.prmtop");
    let coordinate_path = temp.path().join("roundtrip.inpcrd");
    AmberSystemWriter::write_paths(&topology_path, &coordinate_path, &system).unwrap();
    let roundtrip = AmberSystemReader::read_paths(
        &topology_path,
        &coordinate_path,
        AmberReadOptions::default(),
    )
    .unwrap();

    assert_eq!(roundtrip.topology.structure, system.topology.structure);
    assert_eq!(roundtrip.topology.topology, system.topology.topology);
    assert_eq!(roundtrip.topology.charges_e, system.topology.charges_e);
    assert_eq!(roundtrip.topology.atom_types, system.topology.atom_types);
    assert_eq!(
        roundtrip.topology.nonbonded_type_indexes,
        system.topology.nonbonded_type_indexes
    );
    assert_eq!(roundtrip.topology.cell, system.topology.cell);
    assert_eq!(roundtrip.coordinates.title, system.coordinates.title);
    assert_eq!(
        roundtrip.coordinates.frame.time(),
        system.coordinates.frame.time()
    );
    for (actual, expected) in roundtrip
        .coordinates
        .frame
        .positions()
        .iter()
        .zip(system.coordinates.frame.positions())
    {
        assert!((actual - expected).abs() < 1.0e-7);
    }
    for (actual, expected) in roundtrip
        .coordinates
        .frame
        .velocities()
        .unwrap()
        .iter()
        .zip(system.coordinates.frame.velocities().unwrap())
    {
        assert!((actual - expected).abs() < 1.0e-7);
    }

    let positions = system.coordinates.frame.positions();
    let original = system
        .topology
        .hamiltonian
        .evaluate_reference(positions)
        .unwrap();
    let written = roundtrip
        .topology
        .hamiltonian
        .evaluate_reference(positions)
        .unwrap();
    assert!((written.energy_kj_per_mol - original.energy_kj_per_mol).abs() < 1.0e-5);
    for (actual, expected) in written
        .forces_kj_per_mol_nm
        .iter()
        .zip(&original.forces_kj_per_mol_nm)
    {
        assert!((actual - expected).abs() < 1.0e-5);
    }
}

#[test]
fn writers_preserve_multiple_dihedrals_and_improper_flags() {
    let mut system = AmberSystemReader::read_paths(
        fixture("chain.prmtop"),
        fixture("chain.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    let dihedral = system.topology.topology.dihedrals[0].clone();
    system
        .topology
        .hamiltonian
        .terms
        .push(PotentialTerm::DihedralPeriodic {
            atoms: dihedral.atoms,
            kind: dihedral.kind,
            force_constant_kj_per_mol: 1.0,
            periodicity: 2,
            phase: Angle::new(0.0),
            source: "test second torsion".to_owned(),
        });
    let temp = tempfile::tempdir().unwrap();
    let topology_path = temp.path().join("multiple.prmtop");
    AmberTopologyWriter::write_path(&topology_path, &system.topology).unwrap();
    let roundtrip =
        AmberTopologyReader::read_path(&topology_path, AmberReadOptions::default()).unwrap();
    assert_eq!(roundtrip.topology.dihedrals.len(), 1);
    assert_eq!(roundtrip.topology.exceptions.len(), 1);
    assert_eq!(
        count_terms(&roundtrip, |term| matches!(
            term,
            PotentialTerm::DihedralPeriodic { .. }
        )),
        2
    );

    // AMBER derives 1-4 interactions from proper dihedrals only, so the end pair
    // of an improper must be a plain exclusion.
    system.topology.topology.dihedrals[0].kind = DihedralKind::Improper;
    let improper_path = temp.path().join("improper.prmtop");
    assert!(AmberTopologyWriter::write_path(&improper_path, &system.topology).is_err());
    let ends = [dihedral.atoms[0], dihedral.atoms[3]];
    system.topology.topology.exceptions.clear();
    system
        .topology
        .topology
        .add_exclusion(ends[0], ends[1])
        .unwrap();
    system.topology.hamiltonian.terms.retain(|term| {
        !matches!(term, PotentialTerm::NonbondedLj126 { atoms, .. }
            | PotentialTerm::NonbondedCoulomb { atoms, .. } if *atoms == ends)
    });
    for term in &mut system.topology.hamiltonian.terms {
        if let PotentialTerm::DihedralPeriodic { kind, .. } = term {
            *kind = DihedralKind::Improper;
        }
    }
    AmberTopologyWriter::write_path(&improper_path, &system.topology).unwrap();
    let improper =
        AmberTopologyReader::read_path(&improper_path, AmberReadOptions::default()).unwrap();
    assert_eq!(improper.topology.dihedrals[0].kind, DihedralKind::Improper);
}

#[test]
fn inpcrd_writer_round_trips_triclinic_optional_fields_and_rejects_losses() {
    let mut frame = Frame::new(vec![0.1, -0.2, 0.3, 0.4, 0.5, -0.6]).unwrap();
    frame
        .set_cell(Some(
            Cell::new(
                [[2.0, 0.0, 0.0], [0.3, 2.5, 0.0], [0.2, 0.4, 3.0]],
                [Periodicity::Periodic; 3],
            )
            .unwrap(),
        ))
        .unwrap();
    let coordinates = mol_io::AmberCoordinates {
        frame,
        title: "triclinic".to_owned(),
    };
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("triclinic.inpcrd");
    AmberInpcrdWriter::write_path(&path, &coordinates).unwrap();
    let roundtrip =
        AmberInpcrdReader::read_path(&path, Some(2), AmberReadOptions::default()).unwrap();
    let expected_cell = coordinates.frame.cell().unwrap();
    let actual_cell = roundtrip.frame.cell().unwrap();
    for (actual, expected) in actual_cell
        .vectors
        .iter()
        .flatten()
        .zip(expected_cell.vectors.iter().flatten())
    {
        assert!((actual - expected).abs() < 1.0e-7);
    }
    for (actual, expected) in roundtrip
        .frame
        .positions()
        .iter()
        .zip(coordinates.frame.positions())
    {
        assert!((actual - expected).abs() < 1.0e-7);
    }

    let mut lossy = coordinates.clone();
    lossy.frame.set_forces(Some(vec![0.0; 6])).unwrap();
    assert!(AmberInpcrdWriter::write_path(temp.path().join("forces.inpcrd"), &lossy).is_err());
    lossy.frame.set_forces(None).unwrap();
    lossy.frame.set_step(Some(1));
    assert!(AmberInpcrdWriter::write_path(temp.path().join("step.inpcrd"), &lossy).is_err());
    lossy.frame.set_step(None);
    lossy.title = "bad\nTitle".to_owned();
    assert!(AmberInpcrdWriter::write_path(temp.path().join("title.inpcrd"), &lossy).is_err());
}

#[test]
fn system_writer_uses_inpcrd_for_triclinic_boxes() {
    let mut system = AmberSystemReader::read_paths(
        fixture("chain.prmtop"),
        fixture("chain.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    let cell = Cell::new(
        [[2.0, 0.0, 0.0], [0.3, 2.5, 0.0], [0.2, 0.4, 3.0]],
        [Periodicity::Periodic; 3],
    )
    .unwrap();
    system.topology.cell = Some(cell);
    system.coordinates.frame.set_cell(Some(cell)).unwrap();
    let temp = tempfile::tempdir().unwrap();
    let topology_path = temp.path().join("triclinic.prmtop");
    let coordinate_path = temp.path().join("triclinic.inpcrd");
    AmberSystemWriter::write_paths(&topology_path, &coordinate_path, &system).unwrap();
    let roundtrip = AmberSystemReader::read_paths(
        &topology_path,
        &coordinate_path,
        AmberReadOptions::default(),
    )
    .unwrap();
    let actual = roundtrip.topology.cell.unwrap();
    for (actual, expected) in actual
        .vectors
        .iter()
        .flatten()
        .zip(cell.vectors.iter().flatten())
    {
        assert!((actual - expected).abs() < 1.0e-7);
    }
}

#[test]
fn topology_writer_rejects_unrepresentable_ir() {
    let mut topology = read_topology();
    topology
        .topology
        .add_constraint(
            AtomId::from_raw(0),
            AtomId::from_raw(1),
            mol_core::Length::new(0.15),
        )
        .unwrap();
    let temp = tempfile::tempdir().unwrap();
    assert!(
        AmberTopologyWriter::write_path(temp.path().join("constraint.prmtop"), &topology).is_err()
    );

    let mut topology = read_topology();
    topology.structure.bonds[0].order = mol_core::BondOrder::Double;
    assert!(AmberTopologyWriter::write_path(temp.path().join("order.prmtop"), &topology).is_err());

    let mut topology = read_topology();
    for term in &mut topology.hamiltonian.terms {
        if let PotentialTerm::NonbondedCoulomb {
            charge_product_e2, ..
        } = term
        {
            *charge_product_e2 += 1.0;
        }
    }
    assert!(AmberTopologyWriter::write_path(temp.path().join("charge.prmtop"), &topology).is_err());
}

#[test]
fn reads_and_rewrites_a_tleap_topology() {
    let system = AmberSystemReader::read_paths(
        fixture("ala-dipeptide.prmtop"),
        fixture("ala-dipeptide.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    assert_eq!(system.topology.structure.atoms.len(), 22);
    assert_eq!(system.topology.structure.bonds.len(), 21);
    assert_eq!(system.topology.topology.exceptions.len(), 41);
    let positions = system.coordinates.frame.positions();
    let energy = |topology: &mol_io::AmberTopology, dihedral: bool| {
        let mut hamiltonian = topology.hamiltonian.clone();
        if dihedral {
            hamiltonian.pairwise = None;
        }
        hamiltonian
            .terms
            .retain(|term| matches!(term, PotentialTerm::DihedralPeriodic { .. }) == dihedral);
        hamiltonian
            .evaluate_reference(positions)
            .unwrap()
            .energy_kj_per_mol
    };
    // Reference: OpenMM 8.5.2 on the same prmtop, split into torsion and the rest.
    assert!((energy(&system.topology, true) - 40.350_492_386_355_24).abs() < 1.0e-6);
    assert!((energy(&system.topology, false) - -96.144_741_396_923_06).abs() < 1.0e-4);

    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("rewritten.prmtop");
    AmberTopologyWriter::write_path(&path, &system.topology).unwrap();
    let rewritten = AmberTopologyReader::read_path(&path, AmberReadOptions::default()).unwrap();
    assert_eq!(rewritten.topology.exceptions.len(), 41);
    // sander indexes 1-4 coefficients by position, so their order matters.
    let coefficients = |path: &Path| {
        let text = fs::read_to_string(path).unwrap();
        let section = text.split("%FLAG LENNARD_JONES_ACOEF").nth(1).unwrap();
        let values = section.split("%FLAG").next().unwrap();
        values
            .split_whitespace()
            .skip(1)
            .map(|value| value.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let original = coefficients(&fixture("ala-dipeptide.prmtop"));
    let written = coefficients(&path);
    assert_eq!(original.len(), 28);
    assert_eq!(original.len(), written.len());
    for (actual, expected) in written.iter().zip(&original) {
        assert!((actual - expected).abs() <= 1.0e-7 * expected.abs());
    }
    assert_eq!(
        rewritten.topology.exclusions,
        system.topology.topology.exclusions
    );
    for dihedral in [true, false] {
        let difference = energy(&rewritten, dihedral) - energy(&system.topology, dihedral);
        assert!(difference.abs() < 1.0e-5, "{difference}");
    }
}

#[test]
fn reads_and_rewrites_a_solvated_topology_beyond_the_old_pair_limit() {
    let system = AmberSystemReader::read_paths(
        fixture("solvated.prmtop"),
        fixture("solvated.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    assert_eq!(system.topology.structure.atoms.len(), 1546);
    let pairwise = system.topology.hamiltonian.pairwise.as_ref().unwrap();
    assert_eq!(pairwise.type_count, 9);
    assert!(system.topology.hamiltonian.terms.len() < 2000);

    let temp = tempfile::tempdir().unwrap();
    let topology_path = temp.path().join("solvated.prmtop");
    let coordinate_path = temp.path().join("solvated.inpcrd");
    AmberSystemWriter::write_paths(&topology_path, &coordinate_path, &system).unwrap();
    let rewritten = AmberSystemReader::read_paths(
        &topology_path,
        &coordinate_path,
        AmberReadOptions::default(),
    )
    .unwrap();
    let written = rewritten.topology.hamiltonian.pairwise.as_ref().unwrap();
    assert_eq!(written.excluded, pairwise.excluded);
    assert_eq!(written.type_indexes, pairwise.type_indexes);
}
