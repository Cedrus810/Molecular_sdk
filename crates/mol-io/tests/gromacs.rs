#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::fs::{self, File};
use std::io::BufReader;
use std::path::{Path, PathBuf};

use mol_core::{AtomId, Frame, Length, MolError};
use mol_io::{
    GroReader, GromacsMdp, GromacsReadOptions, GromacsSystem, GromacsSystemWriter,
    GromacsTopologyReader, ReadStatus, TrajectoryReader,
};
use mol_model::{
    BoundaryCondition, ForceSwitch, LongRangeElectrostatics, PotentialSwitch, PotentialTerm,
};

fn fixture_directory() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/gromacs")
}

fn read_fixture() -> mol_io::GromacsTopology {
    let directory = fixture_directory();
    GromacsTopologyReader::read_path(
        directory.join("system.top"),
        GromacsReadOptions::new(&directory),
    )
    .unwrap()
}

fn read_gro(path: &Path) -> Frame {
    let mut reader = GroReader::new(BufReader::new(File::open(path).unwrap()));
    let mut frame = Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    frame
}

fn gromacs_system() -> GromacsSystem {
    let mut topology = read_fixture();
    topology.apply_mdp(&GromacsMdp::read_path(fixture_directory().join("validation.mdp")).unwrap());
    let frame = read_gro(&fixture_directory().join("validation.gro"));
    GromacsSystem {
        structure: topology.structure,
        topology: topology.topology,
        hamiltonian: topology.hamiltonian,
        cell: frame.cell().copied(),
        coordinates: Some(frame),
        system_name: Some("writer roundtrip".to_owned()),
    }
}

fn count_terms(
    topology: &mol_io::GromacsTopology,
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
fn expands_includes_macros_templates_and_multiple_dihedral_potentials() {
    let topology = read_fixture();
    assert_eq!(topology.system_name.as_deref(), Some("GROMACS M03 fixture"));
    assert_eq!(topology.defaults.combination_rule, 2);
    assert!(topology.defaults.gen_pairs);
    assert_eq!(topology.defaults.fudge_lj, 0.5);
    assert_eq!(topology.defaults.fudge_qq, 0.5);
    assert_eq!(topology.source_files.len(), 3);
    assert_eq!(topology.structure.atoms.len(), 8);
    assert_eq!(topology.structure.chains.len(), 3);
    assert_eq!(topology.structure.residues.len(), 3);
    assert_eq!(topology.structure.bonds.len(), 5);
    assert_eq!(topology.structure.atoms[0].name, "C1");
    assert_eq!(topology.structure.atoms[0].element.as_deref(), Some("C"));
    assert_eq!(topology.structure.atoms[0].source_number, Some(1));
    assert_eq!(topology.structure.atoms[7].source_number, Some(8));

    assert_eq!(topology.topology.bonds.len(), 3);
    assert_eq!(topology.topology.angles.len(), 2);
    assert_eq!(topology.topology.dihedrals.len(), 1);
    assert_eq!(topology.topology.constraints.len(), 2);
    assert_eq!(topology.topology.exclusions.len(), 7);
    assert_eq!(topology.topology.exceptions.len(), 1);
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
        2
    );
    let mut dihedrals = topology
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralPeriodic {
                phase,
                force_constant_kj_per_mol,
                periodicity,
                ..
            } => Some((phase.as_rad(), *force_constant_kj_per_mol, *periodicity)),
            _ => None,
        });
    let first_dihedral = dihedrals.next().unwrap();
    let second_dihedral = dihedrals.next().unwrap();
    assert!((first_dihedral.0 - std::f64::consts::PI).abs() < 1.0e-12);
    assert_eq!(first_dihedral.1, 2.0);
    assert_eq!(first_dihedral.2, 3);
    assert_eq!(second_dihedral.0, 0.0);
    assert_eq!(second_dihedral.1, 1.0);
    assert_eq!(second_dihedral.2, 1);
    assert!(dihedrals.next().is_none());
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

    let exception = &topology.topology.exceptions[0];
    assert_eq!(exception.first, AtomId::from_raw(0));
    assert_eq!(exception.second, AtomId::from_raw(3));
    assert_eq!(exception.charge_scale, 0.5);
    assert_eq!(exception.lj_scale, 1.0);
    assert_eq!(exception.lj_sigma, Some(Length::new(0.31)));
    assert_eq!(exception.lj_epsilon_kj_per_mol, Some(0.08));
    let exception_lj = topology
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::NonbondedLj126 {
                atoms,
                sigma,
                epsilon_kj_per_mol,
                ..
            } if *atoms == [AtomId::from_raw(0), AtomId::from_raw(3)] => {
                Some((*sigma, *epsilon_kj_per_mol))
            }
            _ => None,
        })
        .unwrap();
    assert_eq!(exception_lj.0.as_nm(), 0.31);
    assert_eq!(exception_lj.1, 0.08);

    let pairwise = topology.hamiltonian.pairwise.as_ref().unwrap();
    assert_eq!(pairwise.type_count, 3);
    assert_eq!(pairwise.excluded.len(), 8);
    let override_lj = pairwise
        .lj_parameters(pairwise.type_indexes[0], pairwise.type_indexes[4])
        .unwrap();
    assert_eq!(override_lj.sigma.as_nm(), 0.36);
    assert_eq!(override_lj.epsilon_kj_per_mol, 0.22);
}

#[test]
fn applies_mdp_and_evaluates_forces_with_zero_net_force() {
    let mut topology = read_fixture();
    let mdp = GromacsMdp::read_path(fixture_directory().join("run.mdp")).unwrap();
    topology.apply_mdp(&mdp);
    assert_eq!(
        topology.hamiltonian.settings.boundary,
        BoundaryCondition::Periodic
    );
    assert_eq!(
        topology.hamiltonian.settings.long_range_electrostatics,
        LongRangeElectrostatics::Cutoff
    );
    assert_eq!(topology.hamiltonian.settings.cutoff, Some(Length::new(1.0)));
    assert_eq!(
        topology.hamiltonian.settings.force_switch,
        ForceSwitch::Switch
    );
    assert_eq!(
        topology.hamiltonian.settings.lj_potential_switch,
        PotentialSwitch::None
    );
    assert_eq!(
        topology.hamiltonian.settings.switch_distance,
        Some(Length::new(0.8))
    );

    let positions = [
        0.0, 0.0, 0.0, 0.10, 0.0, 0.0, 0.20, 0.10, 0.0, 0.25, 0.15, 0.08, 0.50, 0.50, 0.50, 0.55,
        0.50, 0.50, 0.80, 0.80, 0.80, 0.85, 0.80, 0.80,
    ];
    let evaluation = topology.hamiltonian.evaluate_reference(&positions).unwrap();
    assert!(evaluation.energy_kj_per_mol.is_finite());
    for component in 0..3 {
        let net = (0..8)
            .map(|atom| evaluation.forces_kj_per_mol_nm[atom * 3 + component])
            .sum::<f64>();
        assert!(
            net.abs() < 1.0e-10,
            "net force component {component}: {net}"
        );
    }
}

#[test]
fn rejects_include_escapes_cycles_and_unsupported_functions() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path().join("root");
    fs::create_dir(&root).unwrap();
    let outside = temp.path().join("outside.itp");
    fs::write(&outside, "[ defaults ]\n1 2 no 0.5 0.5\n").unwrap();
    let escaping = root.join("escaping.top");
    fs::write(&escaping, "#include \"../outside.itp\"\n").unwrap();
    let error =
        GromacsTopologyReader::read_path(&escaping, GromacsReadOptions::new(&root)).unwrap_err();
    assert!(error.to_string().contains("escapes approved include roots"));

    let cyclic = root.join("cyclic.top");
    fs::write(&cyclic, "#include \"cyclic.top\"\n").unwrap();
    assert!(GromacsTopologyReader::read_path(&cyclic, GromacsReadOptions::new(&root)).is_err());

    let unsupported = root.join("unsupported.top");
    fs::write(
        &unsupported,
        concat!(
            "[ defaults ]\n1 2 no 0.5 0.5\n",
            "[ atomtypes ]\nC 6 12.0 0.0 A 0.3 0.1\n",
            "[ moleculetype ]\nM 3\n[ atoms ]\n1 C 1 MOL C1 1 0.0 12.0\n2 C 1 MOL C2 1 0.0 12.0\n",
            "[ bonds ]\n1 2 2 0.1 100\n",
            "[ system ]\nS\n[ molecules ]\nM 1\n",
        ),
    )
    .unwrap();
    assert!(
        GromacsTopologyReader::read_path(&unsupported, GromacsReadOptions::new(&root)).is_err()
    );
}

#[test]
fn enforces_atom_and_nonbonded_pair_caps() {
    let directory = fixture_directory();
    let mut options = GromacsReadOptions::new(&directory);
    options.max_atoms = 7;
    assert!(GromacsTopologyReader::read_path(directory.join("system.top"), options).is_err());

    let mut options = GromacsReadOptions::new(&directory);
    options.max_nonbonded_pairs = 1;
    assert!(GromacsTopologyReader::read_path(directory.join("system.top"), options).is_err());
}

#[test]
fn generated_pairs_apply_fudge_factors() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    fs::write(
        root.join("generated.top"),
        concat!(
            "*****\n* force-field banner *\n[ defaults ]\n1 2 yes 0.5 0.25\n",
            "[ atomtypes ]\nC 6 12.0 0.0 A 0.3 0.2\n",
            "[ moleculetype ]\nM 3\n",
            "[ atoms ]\n1 C 1 MOL C1 1 0.1 12.0\n2 C 1 MOL C2 1 0.1 12.0\n3 C 1 MOL C3 1 0.1 12.0\n4 C 1 MOL C4 1 0.1 12.0\n",
            "[ bonds ]\n1 2 1 0.1 100\n2 3 1 0.1 100\n3 4 1 0.1 100\n[ pairs ]\n1 4 1\n",
            "[ system ]\nS\n[ molecules ]\nM 1\n",
        ),
    )
    .unwrap();
    let topology =
        GromacsTopologyReader::read_path(root.join("generated.top"), GromacsReadOptions::new(root))
            .unwrap();
    assert_eq!(topology.topology.exclusions.len(), 5);
    assert_eq!(topology.topology.exceptions.len(), 1);
    let exception = &topology.topology.exceptions[0];
    assert_eq!(exception.lj_scale, 0.5);
    assert_eq!(exception.charge_scale, 0.25);
    assert!(exception.lj_sigma.is_none());
    let lj = topology
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::NonbondedLj126 {
                atoms,
                epsilon_kj_per_mol,
                ..
            } if *atoms == [AtomId::from_raw(0), AtomId::from_raw(3)] => Some(*epsilon_kj_per_mol),
            _ => None,
        })
        .unwrap();
    assert!((lj - 0.1).abs() < 1.0e-14);

    // gen-pairs supplies parameters only: without [ pairs ] the 1-4 pair is excluded.
    let text = fs::read_to_string(root.join("generated.top")).unwrap();
    let unlisted = text.replace("[ pairs ]\n1 4 1\n", "");
    assert_ne!(unlisted, text);
    fs::write(root.join("unlisted.top"), unlisted).unwrap();
    // Default options accept files beside the topology, wherever it is.
    let topology =
        GromacsTopologyReader::read_path(root.join("unlisted.top"), GromacsReadOptions::default())
            .unwrap();
    assert_eq!(topology.topology.exclusions.len(), 6);
    assert!(topology.topology.exceptions.is_empty());
}

#[test]
fn combination_rule_one_converts_c6_c12_to_lj126() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let sigma = 0.35_f64;
    let epsilon = 0.2_f64;
    let c6 = 4.0 * epsilon * sigma.powi(6);
    let c12 = 4.0 * epsilon * sigma.powi(12);
    fs::write(
        root.join("c6.top"),
        format!(
            concat!(
                "[ defaults ]\n1 1 no 0.5 0.5\n",
                "[ atomtypes ]\nC 6 12.0 0.0 A {c6:.16e} {c12:.16e}\n",
                "[ moleculetype ]\nM 3\n",
                "[ atoms ]\n1 C 1 MOL C1 1 0.1 12.0\n2 C 1 MOL C2 1 -0.1 12.0\n",
                "[ system ]\nS\n[ molecules ]\nM 1\n",
            ),
            c6 = c6,
            c12 = c12,
        ),
    )
    .unwrap();
    let topology =
        GromacsTopologyReader::read_path(root.join("c6.top"), GromacsReadOptions::new(root))
            .unwrap();
    let pairwise = topology.hamiltonian.pairwise.as_ref().unwrap();
    let lj = pairwise.lj_parameters(0, 0).unwrap();
    let lj = (lj.sigma.as_nm(), lj.epsilon_kj_per_mol);
    assert!((lj.0 - sigma).abs() < 1.0e-12);
    assert!((lj.1 - epsilon).abs() < 1.0e-12);
}

#[test]
fn mdp_rejects_conflicting_switch_and_warns_on_conflicting_cutoffs() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("bad.mdp");
    fs::write(
        &path,
        "pbc = xyz\ncoulombtype = cut-off\nrvdw = 0.9\nrcoulomb = 1.0\nvdw-modifier = force-switch\nrvdw-switch = 0.8\n",
    )
    .unwrap();
    let mdp = GromacsMdp::read_path(&path).unwrap();
    assert!(mdp.settings.cutoff.is_none());
    assert!(!mdp.warnings.is_empty());

    fs::write(
        &path,
        "pbc = xyz\ncoulombtype = cut-off\nrvdw = 1.0\nrcoulomb = 1.0\nvdw-modifier = force-switch\nrvdw-switch = 1.0\n",
    )
    .unwrap();
    assert!(matches!(
        GromacsMdp::read_path(&path),
        Err(MolError::InvalidData { .. })
    ));
}

#[test]
fn mdp_defaults_and_dielectrics_are_preserved() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("settings.mdp");
    fs::write(
        &path,
        concat!(
            "pbc = xyz\n",
            "coulombtype = Cut-off\n",
            "vdwtype = Cut-off\n",
            "rvdw = 1.0\n",
            "rcoulomb = 1.0\n",
            "epsilon-r = 2.0\n",
            "epsilon-rf = 0\n",
        ),
    )
    .unwrap();
    let mdp = GromacsMdp::read_path(&path).unwrap();
    assert_eq!(mdp.settings.force_switch, ForceSwitch::None);
    assert_eq!(mdp.settings.lj_potential_switch, PotentialSwitch::Shift);
    assert_eq!(
        mdp.settings.coulomb_potential_switch,
        PotentialSwitch::Shift
    );
    assert_eq!(mdp.settings.dielectric_constant, Some(2.0));
    assert_eq!(mdp.settings.reaction_field_dielectric_constant, Some(0.0));

    fs::write(
        &path,
        concat!(
            "pbc = xyz\n",
            "coulombtype = Cut-off\n",
            "vdwtype = Cut-off\n",
            "rvdw = 1.0\n",
            "rcoulomb = 1.0\n",
            "vdw-modifier = None\n",
            "coulomb-modifier = None\n",
        ),
    )
    .unwrap();
    let mdp = GromacsMdp::read_path(&path).unwrap();
    assert_eq!(mdp.settings.lj_potential_switch, PotentialSwitch::None);
    assert_eq!(mdp.settings.coulomb_potential_switch, PotentialSwitch::None);
    assert_eq!(mdp.settings.dielectric_constant, Some(1.0));

    fs::write(
        &path,
        concat!(
            "pbc = xyz\n",
            "coulombtype = Cut-off\n",
            "vdwtype = Cut-off\n",
            "rvdw = 1.0\n",
            "rcoulomb = 1.0\n",
            "vdw-modifier = Potential-switch\n",
            "rvdw-switch = 0.8\n",
        ),
    )
    .unwrap();
    let mdp = GromacsMdp::read_path(&path).unwrap();
    assert_eq!(mdp.settings.force_switch, ForceSwitch::None);
    assert_eq!(mdp.settings.lj_potential_switch, PotentialSwitch::Switch);
    assert_eq!(mdp.settings.switch_distance, Some(Length::new(0.8)));
}

#[test]
fn coulomb_potential_shift_matches_gromacs_reference_values() {
    let topology = read_fixture();
    let mut exception_pairs = topology
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::NonbondedLj126 { atoms, .. }
            | PotentialTerm::NonbondedCoulomb { atoms, .. } => Some(*atoms),
            _ => None,
        })
        .collect::<Vec<_>>();
    exception_pairs.sort_by_key(|atoms| (atoms[0].index(), atoms[1].index()));
    exception_pairs.dedup();
    let mut hamiltonian = topology.hamiltonian.clone();
    if let Some(pairwise) = &mut hamiltonian.pairwise {
        for lj in &mut pairwise.lj {
            lj.sigma = Length::new(1.0);
            lj.epsilon_kj_per_mol = 0.0;
        }
    }
    hamiltonian.terms = exception_pairs
        .into_iter()
        .map(|atoms| PotentialTerm::NonbondedCoulomb {
            atoms,
            charge_product_e2: 0.0,
            source: "exception marker".to_owned(),
        })
        .collect();

    let temp = tempfile::tempdir().unwrap();
    let default_path = temp.path().join("default.mdp");
    let none_path = temp.path().join("none.mdp");
    fs::write(
        &default_path,
        concat!(
            "pbc = xyz\n",
            "coulombtype = Cut-off\n",
            "vdwtype = Cut-off\n",
            "rvdw = 1.0\n",
            "rcoulomb = 1.0\n",
            "dispcorr = no\n",
        ),
    )
    .unwrap();
    fs::write(
        &none_path,
        concat!(
            "pbc = xyz\n",
            "coulombtype = Cut-off\n",
            "vdwtype = Cut-off\n",
            "rvdw = 1.0\n",
            "rcoulomb = 1.0\n",
            "vdw-modifier = None\n",
            "coulomb-modifier = None\n",
            "dispcorr = no\n",
        ),
    )
    .unwrap();
    let positions = [
        0.100_f64, 0.100, 0.100, 0.200, 0.100, 0.100, 0.300, 0.120, 0.100, 0.400, 0.120, 0.100,
        0.550, 0.120, 0.100, 0.650, 0.120, 0.100, 0.550, 0.300, 0.100, 0.650, 0.300, 0.100,
    ]
    .into_iter()
    .map(|value| f64::from(value as f32))
    .collect::<Vec<_>>();
    let cell = mol_core::Cell::orthogonal([3.0; 3], [mol_core::Periodicity::Periodic; 3]).unwrap();
    for (path, expected) in [(&default_path, -5.144051), (&none_path, -2.365339)] {
        hamiltonian.settings = GromacsMdp::read_path(path).unwrap().settings;
        let energy = hamiltonian
            .evaluate_reference_in_cell(&positions, &cell)
            .unwrap()
            .energy_kj_per_mol;
        assert!(
            (energy - expected).abs() < 1.0e-3,
            "{}: {energy} vs {expected}",
            path.display()
        );
    }
}

#[test]
fn writer_round_trips_topology_coordinates_and_reference_values() {
    let system = gromacs_system();
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("written.top");
    let gro = temp.path().join("written.gro");
    let mdp = temp.path().join("written.mdp");
    let summary = GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    assert_eq!(summary.atoms, 8);
    assert_eq!(summary.molecule_types, 2);
    assert!(summary
        .warnings
        .iter()
        .any(|warning| warning.contains("rounded")));

    let written_top = fs::read_to_string(&top).unwrap();
    let exclusions = written_top
        .split("[ exclusions ]")
        .nth(1)
        .unwrap()
        .split('[')
        .next()
        .unwrap();
    for exception in &system.topology.exceptions {
        let first = exception.first.index() + 1;
        let second = exception.second.index() + 1;
        assert!(exclusions.lines().any(|line| {
            let pair = line
                .split_whitespace()
                .map(|value| value.parse::<usize>().unwrap())
                .collect::<Vec<_>>();
            pair == [first, second] || pair == [second, first]
        }));
    }

    let mut reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    reread.apply_mdp(&GromacsMdp::read_path(&mdp).unwrap());
    let frame = read_gro(&gro);
    assert_eq!(reread.structure.atoms.len(), system.structure.atoms.len());
    assert_eq!(reread.topology.bonds.len(), system.topology.bonds.len());
    assert_eq!(reread.topology.angles.len(), system.topology.angles.len());
    assert_eq!(
        reread.topology.dihedrals.len(),
        system.topology.dihedrals.len()
    );
    assert_eq!(
        reread.topology.constraints.len(),
        system.topology.constraints.len()
    );
    assert_eq!(
        reread.topology.exclusions.len(),
        system.topology.exclusions.len()
    );
    assert_eq!(
        reread.topology.exceptions.len(),
        system.topology.exceptions.len()
    );
    assert_eq!(reread.hamiltonian.settings, system.hamiltonian.settings);

    let positions = frame
        .positions()
        .iter()
        .map(|value| f64::from(*value as f32))
        .collect::<Vec<_>>();
    let before = system
        .hamiltonian
        .evaluate_reference_in_cell(&positions, frame.cell().unwrap())
        .unwrap();
    let after = reread
        .hamiltonian
        .evaluate_reference_in_cell(&positions, frame.cell().unwrap())
        .unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-8);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-8);
    }

    let original_pairwise = system.hamiltonian.pairwise.as_ref().unwrap();
    let reread_pairwise = reread.hamiltonian.pairwise.as_ref().unwrap();
    let original_override = original_pairwise
        .lj_parameters(
            original_pairwise.type_indexes[0],
            original_pairwise.type_indexes[4],
        )
        .unwrap();
    let reread_override = reread_pairwise
        .lj_parameters(
            reread_pairwise.type_indexes[0],
            reread_pairwise.type_indexes[4],
        )
        .unwrap();
    assert!((original_override.sigma.as_nm() - reread_override.sigma.as_nm()).abs() < 1.0e-12);
    assert!(
        (original_override.epsilon_kj_per_mol - reread_override.epsilon_kj_per_mol).abs() < 1.0e-12
    );
}

#[test]
fn writer_preserves_per_pair_charge_scales() {
    let mut system = gromacs_system();
    let exception = &mut system.topology.exceptions[0];
    exception.charge_scale = 0.25;
    exception.charge_product_e2 = None;
    let first_charge =
        system.hamiltonian.pairwise.as_ref().unwrap().charges_e[exception.first.index()];
    let second_charge =
        system.hamiltonian.pairwise.as_ref().unwrap().charges_e[exception.second.index()];
    for term in &mut system.hamiltonian.terms {
        if let PotentialTerm::NonbondedCoulomb {
            atoms,
            charge_product_e2,
            ..
        } = term
        {
            if *atoms == [exception.first, exception.second] {
                *charge_product_e2 = first_charge * second_charge * exception.charge_scale;
            }
        }
    }
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("scaled.top");
    let gro = temp.path().join("scaled.gro");
    let mdp = temp.path().join("scaled.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    let mut reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    reread.apply_mdp(&GromacsMdp::read_path(&mdp).unwrap());
    let exception = &reread.topology.exceptions[0];
    assert_eq!(exception.charge_scale, 0.25);
    assert!(exception.charge_product_e2.is_some());
}

#[test]
fn writer_replaces_missing_gro_names_with_placeholders() {
    let mut system = gromacs_system();
    system.structure.atoms[0].name.clear();
    system.structure.residues[0].name.clear();
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("placeholder.top");
    let gro = temp.path().join("placeholder.gro");
    let mdp = temp.path().join("placeholder.mdp");
    let summary = GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    assert!(summary
        .warnings
        .iter()
        .any(|warning| warning.contains("placeholders")));
    let mut reader = GroReader::new(BufReader::new(File::open(gro).unwrap()));
    let mut frame = Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    let metadata = reader.structure_metadata().unwrap();
    assert_eq!(metadata.particles[0].name, "A0001");
    assert_eq!(metadata.particles[0].residue_name.as_deref(), Some("MOL"));
}

fn read_text(text: &str) -> mol_core::MolResult<mol_io::GromacsTopology> {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("types.top");
    fs::write(&path, text).unwrap();
    GromacsTopologyReader::read_path(&path, GromacsReadOptions::default())
}

const TYPED: &str = "
[ defaults ]
1 2 yes 0.5 0.5
[ atomtypes ]
; CX uses the bonded type C
CX C 6 12.0 0.1 A 0.3 0.2
N 7 14.0 -0.1 A 0.3 0.2
HW 1 1.0 0.4 A 0.0 0.0
OW 8 16.0 -0.8 A 0.3 0.6
MW 0 0.0 0.0 D 0.0 0.0
[ bondtypes ]
N C 1 0.14 1000
[ angletypes ]
C N C 1 120 50
[ dihedraltypes ]
X C N X 9 0 1.0 1
C N C N 9 180 2.0 2
C N C N 9 0 3.0 3
X X C N 4 180 4.0 2
C N 1 0 9.0 5
[ moleculetype ]
M 3
[ atoms ]
1 CX 1 GLY A1 1
2 N -2 GLY A2 1 0.5
3 CX -2 GLY A3 1 0.2 13.0
4 N -2 GLY A4 1
[ bonds ]
1 2 1
2 3 1
4 3 1
[ angles ]
1 2 3 1
[ dihedrals ]
4 3 2 1 9
2 1 4 3 9
[ dihedrals ]
1 2 3 4 4
[ moleculetype ]
SOL 2
[ atoms ]
1 OW 1 SOL OW 1
2 HW 1 SOL HW1 1
3 HW 1 SOL HW2 1
[ settles ]
1 1 0.09572 0.15139
[ system ]
typed
[ molecules ]
SOL 1
M 1
SOL 2
";

#[test]
fn omitted_parameters_follow_the_grompp_type_lookup_rules() {
    let topology = read_text(TYPED).unwrap();
    assert_eq!(topology.structure.atoms.len(), 13);
    // Omitted charge and mass come from the atom type; residue numbers may be negative.
    let charges = &topology.hamiltonian.pairwise.as_ref().unwrap().charges_e;
    assert_eq!(charges[3..7], [0.1, 0.5, 0.2, -0.1]);
    assert_eq!(topology.structure.atoms[5].mass.unwrap().as_da(), 13.0);
    assert_eq!(topology.structure.residues[2].source_number, Some(-2));

    let mut proper = Vec::new();
    let mut improper = Vec::new();
    for term in &topology.hamiltonian.terms {
        match term {
            PotentialTerm::BondHarmonic {
                force_constant_kj_per_mol_nm2,
                ..
            } => assert_eq!(*force_constant_kj_per_mol_nm2, 1000.0),
            PotentialTerm::AngleHarmonic {
                force_constant_kj_per_mol_rad2,
                ..
            } => assert_eq!(*force_constant_kj_per_mol_rad2, 50.0),
            PotentialTerm::DihedralPeriodic {
                kind,
                force_constant_kj_per_mol,
                periodicity,
                ..
            } => match kind {
                mol_model::DihedralKind::Proper => &mut proper,
                mol_model::DihedralKind::Improper => &mut improper,
            }
            .push((*force_constant_kj_per_mol, *periodicity)),
            _ => {}
        }
    }
    // N C N C reversed is C N C N: both exact lines apply and add up. N C N C
    // written as atoms 2 1 4 3 matches the same entry. The wildcard entries and
    // the two-type entry have fewer exact matches.
    assert_eq!(proper, [(2.0, 2), (3.0, 3), (2.0, 2), (3.0, 3)]);
    assert_eq!(improper, [(4.0, 2)]);
}

#[test]
fn settles_become_constraints_without_a_hydrogen_bond_between_hydrogens() {
    let topology = read_text(TYPED).unwrap();
    assert_eq!(topology.topology.constraints.len(), 9);
    assert_eq!(topology.topology.constraints[2].distance.as_nm(), 0.15139);
    // Two O-H bonds in each water and three bonds in M.
    assert_eq!(topology.structure.bonds.len(), 9);
    assert!(topology
        .topology
        .exclusions
        .iter()
        .any(|pair| (pair.first.index(), pair.second.index()) == (1, 2)));
}

#[test]
fn missing_types_and_unsupported_particles_are_rejected() {
    for (from, to, expected) in [
        ("N C 1 0.14 1000\n", "", "no [bondtypes] entry matches"),
        ("C N C 1 120 50\n", "", "no [angletypes] entry matches"),
        (
            "X X C N 4 180 4.0 2\n",
            "",
            "no [dihedraltypes] entry matches",
        ),
        ("2 HW 1 SOL HW1 1\n", "2 MW 1 SOL HW1 1\n", "virtual-site"),
        (
            "1 2 3 4 4\n",
            "1 2 3 4 3\n",
            "dihedral functions 1, 4, and 9",
        ),
        (
            "[ defaults ]",
            "#define _FF_AMBER_LEAP_ATOM_REORDERING\n[ defaults ]",
            "LEaP improper reordering",
        ),
    ] {
        let text = TYPED.replacen(from, to, 1);
        assert_ne!(text, TYPED);
        let error = read_text(&text).unwrap_err().to_string();
        assert!(error.contains(expected), "{error}");
    }
}

#[test]
fn reads_a_solvated_protein_written_by_grompp() {
    let directory = fixture_directory();
    let topology = GromacsTopologyReader::read_path(
        directory.join("solvated.top"),
        GromacsReadOptions::default(),
    )
    .unwrap();
    assert_eq!(topology.structure.atoms.len(), 1107);
    assert_eq!(topology.topology.constraints.len(), 3 * 285);
    assert_eq!(topology.molecule_instances.len(), 286);
}

#[test]
fn writer_accepts_settle_constraints_without_structure_bonds() {
    let directory = fixture_directory();
    let mut topology = GromacsTopologyReader::read_path(
        directory.join("solvated.top"),
        GromacsReadOptions::default(),
    )
    .unwrap();
    topology.apply_mdp(&GromacsMdp::read_path(directory.join("solvated.mdp")).unwrap());
    let frame = read_gro(&directory.join("solvated.gro"));
    let system = GromacsSystem {
        structure: topology.structure,
        topology: topology.topology,
        hamiltonian: topology.hamiltonian,
        cell: frame.cell().copied(),
        coordinates: Some(frame),
        system_name: Some("SETTLE roundtrip".to_owned()),
    };
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("settle.top");
    let gro = temp.path().join("settle.gro");
    let mdp = temp.path().join("settle.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    let reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    assert_eq!(reread.structure.atoms.len(), 1107);
    assert_eq!(reread.topology.constraints.len(), 855);
    assert_eq!(reread.topology.bonds.len(), 254);
}
