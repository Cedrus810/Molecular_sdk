#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::BufReader;
use std::path::{Path, PathBuf};

use mol_core::{AtomId, Cell, Frame, Length, MolError, Periodicity};
use mol_io::{
    GroReader, GromacsDihedralTable, GromacsMdp, GromacsReadOptions, GromacsRestraintPotential,
    GromacsSystem, GromacsSystemWriter, GromacsTopologyReader, ReadStatus, TrajectoryReader,
};
use mol_model::{
    BoundaryCondition, ForceSwitch, LongRangeElectrostatics, PmeSettings, PotentialSwitch,
    PotentialTerm,
};
use mol_ops::{SliceInput, SliceOptions, SystemSlicer};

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
    topology
        .apply_mdp(&GromacsMdp::read_path(fixture_directory().join("validation.mdp")).unwrap())
        .unwrap();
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

fn dihedral_atoms(topology: &mol_io::GromacsTopology) -> Vec<[usize; 4]> {
    topology
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralPeriodic { atoms, .. } => Some(atoms.map(|atom| atom.index())),
            _ => None,
        })
        .collect()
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
    topology.apply_mdp(&mdp).unwrap();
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
fn mdp_constraints_convert_selected_bonds_and_remove_their_terms() {
    let text = "
[ defaults ]
1 2 yes 0.5 0.5
[ atomtypes ]
C 6 12.0 0.0 A 0.3 0.2
H 1 1.0 0.0 A 0.3 0.1
[ moleculetype ]
M 3
[ atoms ]
1 C 1 MOL C1 1
2 C 1 MOL C2 2
3 H 1 MOL H1 3
[ bonds ]
1 2 1 0.14 1000
2 3 1 0.10 1000
[ system ]
constraints
[ molecules ]
M 1
";
    let write_mdp = |directory: &Path, name: &str, mode: &str| {
        let path = directory.join(name);
        fs::write(
            &path,
            format!(
                "pbc = xyz\ncoulombtype = Cut-off\nrvdw = 1.0\nrcoulomb = 1.0\nvdw-modifier = None\ncoulomb-modifier = None\nconstraints = {mode}\n"
            ),
        )
        .unwrap();
        GromacsMdp::read_path(path).unwrap()
    };

    let temp = tempfile::tempdir().unwrap();
    let mut topology = read_text(text).unwrap();
    assert_eq!(topology.topology.bonds.len(), 2);
    assert_eq!(topology.topology.constraints.len(), 0);
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::BondHarmonic { .. }
        )),
        2
    );
    topology
        .apply_mdp(&write_mdp(temp.path(), "h-bonds.mdp", "h-bonds"))
        .unwrap();
    assert_eq!(topology.topology.bonds.len(), 2);
    assert_eq!(topology.topology.constraints.len(), 1);
    assert_eq!(
        topology.topology.constraints[0].atoms,
        [AtomId::from_raw(1), AtomId::from_raw(2)]
    );
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::BondHarmonic { .. }
        )),
        1
    );

    let mut topology = read_text(text).unwrap();
    topology
        .apply_mdp(&write_mdp(temp.path(), "all-bonds.mdp", "all-bonds"))
        .unwrap();
    assert_eq!(topology.topology.bonds.len(), 2);
    assert_eq!(topology.topology.constraints.len(), 2);
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::BondHarmonic { .. }
        )),
        0
    );

    let mut topology = read_text(text).unwrap();
    assert!(topology
        .apply_mdp(&write_mdp(temp.path(), "h-angles.mdp", "h-angles"))
        .is_err());
}

#[test]
fn mdp_constraints_reject_conflicting_explicit_distance() {
    let text = "
[ defaults ]
1 2 yes 0.5 0.5
[ atomtypes ]
C 6 12.0 0.0 A 0.3 0.2
H 1 1.0 0.0 A 0.3 0.1
[ moleculetype ]
M 3
[ atoms ]
1 C 1 MOL C1 1
2 C 1 MOL C2 2
3 H 1 MOL H1 3
[ bonds ]
1 2 1 0.14 1000
2 3 1 0.10 1000
[ constraints ]
2 3 1 0.11
[ system ]
constraints
[ molecules ]
M 1
";
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("conflict.mdp");
    fs::write(
        &path,
        "pbc = xyz\ncoulombtype = Cut-off\nrvdw = 1.0\nrcoulomb = 1.0\nvdw-modifier = None\ncoulomb-modifier = None\nconstraints = h-bonds\n",
    )
    .unwrap();
    let mut topology = read_text(text).unwrap();
    assert!(topology
        .apply_mdp(&GromacsMdp::read_path(path).unwrap())
        .is_err());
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
fn mdp_reads_pme_parameters_and_writer_round_trips_them() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("pme.mdp");
    fs::write(
        &path,
        concat!(
            "pbc = xyz\ncoulombtype = PME\nrvdw = 0.9\nrcoulomb = 0.9\n",
            "ewald-rtol = 1e-5\nfourier-nx = 32\nfourier-ny = 40\nfourier-nz = 48\npme-order = 5\n",
        ),
    )
    .unwrap();
    let mdp = GromacsMdp::read_path(&path).unwrap();
    let pme = mdp.settings.pme.unwrap();
    assert!(pme.beta_per_nm.unwrap() > 0.0);
    assert_eq!((pme.nx, pme.ny, pme.nz), (Some(32), Some(40), Some(48)));
    assert_eq!(pme.interpolation_order, Some(5));

    let mut system = gromacs_system();
    system.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
    system.hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    system.hamiltonian.settings.cutoff = Some(Length::new(0.9));
    system.hamiltonian.settings.force_switch = ForceSwitch::None;
    system.hamiltonian.settings.lj_potential_switch = PotentialSwitch::None;
    system.hamiltonian.settings.coulomb_potential_switch = PotentialSwitch::None;
    system.hamiltonian.settings.switch_distance = None;
    system.hamiltonian.settings.pme = Some(PmeSettings {
        beta_per_nm: Some(3.0),
        nx: Some(32),
        ny: Some(40),
        nz: Some(48),
        fourier_spacing_nm: None,
        interpolation_order: Some(5),
    });
    let top = temp.path().join("pme.top");
    let gro = temp.path().join("pme.gro");
    let written = temp.path().join("written.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &written, &system).unwrap();
    let text = fs::read_to_string(&written).unwrap();
    assert!(text.contains("ewald-rtol ="));
    assert!(text.contains("fourier-nx = 32"));
    assert!(text.contains("fourier-ny = 40"));
    assert!(text.contains("fourier-nz = 48"));
    assert!(text.contains("pme-order = 5"));
    let reread = GromacsMdp::read_path(&written).unwrap();
    let pme = reread.settings.pme.unwrap();
    assert!((pme.beta_per_nm.unwrap() - 3.0).abs() < 1.0e-12);
    assert_eq!((pme.nx, pme.ny, pme.nz), (Some(32), Some(40), Some(48)));
    assert_eq!(pme.interpolation_order, Some(5));
}

#[test]
fn mdp_preserves_fourier_spacing_without_explicit_grid() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("spacing.mdp");
    fs::write(
        &path,
        concat!(
            "pbc = xyz\ncoulombtype = PME\nrvdw = 0.9\nrcoulomb = 0.9\n",
            "fourierspacing = 0.125\npme-order = 5\n",
        ),
    )
    .unwrap();
    let mdp = GromacsMdp::read_path(&path).unwrap();
    assert_eq!(mdp.settings.pme.unwrap().fourier_spacing_nm, Some(0.125));

    let mut system = gromacs_system();
    system.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
    system.hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    system.hamiltonian.settings.cutoff = Some(Length::new(0.9));
    system.hamiltonian.settings.pme = Some(PmeSettings {
        fourier_spacing_nm: Some(0.125),
        interpolation_order: Some(5),
        ..PmeSettings::default()
    });
    let top = temp.path().join("spacing.top");
    let gro = temp.path().join("spacing.gro");
    let written = temp.path().join("written.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &written, &system).unwrap();
    assert!(fs::read_to_string(&written)
        .unwrap()
        .contains("fourierspacing = 0.125"));
    let reread = GromacsMdp::read_path(&written).unwrap();
    assert_eq!(reread.settings.pme.unwrap().fourier_spacing_nm, Some(0.125));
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
    reread
        .apply_mdp(&GromacsMdp::read_path(&mdp).unwrap())
        .unwrap();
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
    reread
        .apply_mdp(&GromacsMdp::read_path(&mdp).unwrap())
        .unwrap();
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

const LEAP_IMPROPERS: &str = "
#define _FF_AMBER_LEAP_ATOM_REORDERING
[ defaults ]
1 2 yes 0.5 0.5
[ atomtypes ]
C 6 12.0 0.0 A 0.3 0.2
N 7 14.0 0.0 A 0.3 0.2
O 8 16.0 0.0 A 0.3 0.6
H 1 1.0 0.0 A 0.0 0.0
[ dihedraltypes ]
X X N X 4 180 4.0 2
H C N C 4 180 5.0 2
[ moleculetype ]
M 3
[ atoms ]
1 C 1 GLY C1 1
2 C 1 GLY C2 1
3 N 1 GLY N 1
4 C 1 GLY C3 1
5 C 1 GLY C4 1
6 C 1 GLY C5 1
7 N 1 GLY N2 1
8 H 1 GLY H 1
9 H 1 GLY H2 1
10 C 1 GLY C6 1
11 N 1 GLY N3 1
12 C 1 GLY C7 1
[ dihedrals ]
1 2 3 4 4
6 5 7 8 4
9 10 11 12 4
[ system ]
leap impropers
[ molecules ]
M 1
";

#[test]
fn leap_improper_reordering_matches_grompp() {
    let topology = read_text(LEAP_IMPROPERS).unwrap();
    assert_eq!(
        dihedral_atoms(&topology),
        vec![[0, 1, 2, 3], [4, 5, 6, 7], [11, 10, 9, 8]]
    );
}

#[test]
fn leap_reordering_can_be_disabled_per_line() {
    let text = LEAP_IMPROPERS.replacen(
        "6 5 7 8 4\n",
        "#undef _FF_AMBER_LEAP_ATOM_REORDERING\n6 5 7 8 4\n#define _FF_AMBER_LEAP_ATOM_REORDERING\n",
        1,
    );
    let topology = read_text(&text).unwrap();
    assert_eq!(
        dihedral_atoms(&topology),
        vec![[0, 1, 2, 3], [5, 4, 6, 7], [11, 10, 9, 8]]
    );
}

#[test]
fn leap_reordering_uses_default_types_for_explicit_parameters() {
    let text = LEAP_IMPROPERS.replacen("9 10 11 12 4\n", "9 10 11 12 4 180 9.0 2\n", 1);
    let topology = read_text(&text).unwrap();
    assert_eq!(dihedral_atoms(&topology)[2], [11, 10, 9, 8]);
}

#[test]
fn leap_reordering_is_opt_in() {
    let text = LEAP_IMPROPERS.replacen("#define _FF_AMBER_LEAP_ATOM_REORDERING\n", "", 1);
    let topology = read_text(&text).unwrap();
    assert_eq!(
        dihedral_atoms(&topology),
        vec![[0, 1, 2, 3], [5, 4, 6, 7], [8, 9, 10, 11]]
    );
}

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
            "1 2 3 4 10\n",
            "dihedral functions 1, 2, 3, 4, 5, 8, and 9",
        ),
    ] {
        let text = TYPED.replacen(from, to, 1);
        assert_ne!(text, TYPED);
        let error = read_text(&text).unwrap_err().to_string();
        assert!(error.contains(expected), "{error}");
    }
}

#[test]
fn charmm_urey_bradley_and_harmonic_improper_round_trip() {
    let text = "
[ defaults ]
1 2 yes 1.0 1.0
[ atomtypes ]
C 6 12.0 0.0 A 0.3 0.2
N 7 14.0 0.0 A 0.3 0.2
[ bondtypes ]
C N 1 0.14 1000
[ angletypes ]
C N C 5 120 50 0.24 100
[ dihedraltypes ]
C N C N 2 0 4.0
[ moleculetype ]
M 3
[ atoms ]
1 C 1 GLY C1 1
2 N 1 GLY N 1
3 C 1 GLY C2 1
4 N 1 GLY N2 1
[ bonds ]
1 2 1
2 3 1
3 4 1
[ angles ]
1 2 3 5
[ dihedrals ]
1 2 3 4 2
[ system ]
charmm
[ molecules ]
M 1
";
    let mut topology = read_text(text).unwrap();
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::UreyBradley { .. }
        )),
        1
    );
    assert_eq!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::ImproperHarmonic { .. }
        )),
        1
    );
    topology
        .apply_mdp(&GromacsMdp::read_path(fixture_directory().join("validation.mdp")).unwrap())
        .unwrap();
    let mut frame = Frame::new(vec![
        0.0, 0.0, 0.0, 0.1, 0.0, 0.0, 0.2, 0.1, 0.0, 0.3, 0.1, 0.1,
    ])
    .unwrap();
    frame
        .set_cell(Some(
            Cell::orthogonal([2.0; 3], [Periodicity::Periodic; 3]).unwrap(),
        ))
        .unwrap();
    let system = GromacsSystem {
        structure: topology.structure,
        topology: topology.topology,
        hamiltonian: topology.hamiltonian,
        cell: frame.cell().copied(),
        coordinates: Some(frame),
        system_name: Some("charmm".to_owned()),
    };
    let directory = tempfile::tempdir().unwrap();
    let top = directory.path().join("out.top");
    let gro = directory.path().join("out.gro");
    let mdp = directory.path().join("out.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    let output = fs::read_to_string(&top).unwrap();
    assert!(
        output.contains(" 5 ") && output.contains("0.24 100"),
        "{output}"
    );
    assert!(output.contains(" 2 0 4"), "{output}");
    let roundtrip = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    assert_eq!(
        count_terms(&roundtrip, |term| matches!(
            term,
            PotentialTerm::UreyBradley { .. }
        )),
        1
    );
    assert_eq!(
        count_terms(&roundtrip, |term| matches!(
            term,
            PotentialTerm::ImproperHarmonic { .. }
        )),
        1
    );
}

#[test]
#[ignore = "requires experiments/2026-12-28_charmm-validation/charmm27-expanded.top"]
fn reads_real_charmm27_topology() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../experiments/2026-12-28_charmm-validation/charmm27-expanded.top");
    let mut topology =
        GromacsTopologyReader::read_path(&path, GromacsReadOptions::default()).unwrap();
    assert_eq!(topology.structure.atoms.len(), 8647);
    assert_eq!(topology.topology.bonds.len(), 8785);
    assert_eq!(topology.topology.angles.len(), 15844);
    assert_eq!(topology.topology.dihedrals.len(), 24606);
    assert!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::UreyBradley { .. }
        )) > 0
    );
    assert!(
        count_terms(&topology, |term| matches!(
            term,
            PotentialTerm::ImproperHarmonic { .. }
        )) > 0
    );
    let directory = path.parent().unwrap();
    topology
        .apply_mdp(&GromacsMdp::read_path(directory.join("charmm27.mdp")).unwrap())
        .unwrap();
    let frame = read_gro(&directory.join("charmm27.gro"));
    type Predicate = fn(&PotentialTerm) -> bool;
    let groups: [(&str, Predicate); 9] = [
        ("bond", |term: &PotentialTerm| {
            matches!(term, PotentialTerm::BondHarmonic { .. })
        }),
        ("angle", |term: &PotentialTerm| {
            matches!(term, PotentialTerm::AngleHarmonic { .. })
        }),
        ("urey_bradley", |term: &PotentialTerm| {
            matches!(term, PotentialTerm::UreyBradley { .. })
        }),
        ("proper", |term: &PotentialTerm| {
            matches!(
                term,
                PotentialTerm::DihedralPeriodic {
                    kind: mol_model::DihedralKind::Proper,
                    ..
                }
            )
        }),
        ("periodic_improper", |term: &PotentialTerm| {
            matches!(
                term,
                PotentialTerm::DihedralPeriodic {
                    kind: mol_model::DihedralKind::Improper,
                    ..
                }
            )
        }),
        ("harmonic_improper", |term: &PotentialTerm| {
            matches!(term, PotentialTerm::ImproperHarmonic { .. })
        }),
        ("cmap", |term: &PotentialTerm| {
            matches!(term, PotentialTerm::Cmap { .. })
        }),
        ("lj14", |term: &PotentialTerm| {
            matches!(term, PotentialTerm::NonbondedLj126 { .. })
        }),
        ("coulomb14", |term: &PotentialTerm| {
            matches!(term, PotentialTerm::NonbondedCoulomb { .. })
        }),
    ];
    let mut results = std::collections::BTreeMap::<&str, f64>::new();
    for (name, predicate) in groups {
        let mut component = topology.hamiltonian.clone();
        component.terms.retain(predicate);
        component.pairwise = None;
        let energy = component
            .evaluate_reference(frame.positions())
            .unwrap()
            .energy_kj_per_mol;
        results.insert(name, energy);
    }
    let evaluation = topology
        .hamiltonian
        .evaluate_reference_in_cell(frame.positions(), frame.cell().unwrap())
        .unwrap();
    let mut ordinary_lj = topology.hamiltonian.clone();
    ordinary_lj.terms.clear();
    ordinary_lj.pairwise.as_mut().unwrap().charges_e.fill(0.0);
    results.insert(
        "ordinary_lj",
        ordinary_lj
            .evaluate_reference_in_cell(frame.positions(), frame.cell().unwrap())
            .unwrap()
            .energy_kj_per_mol,
    );
    let mut ordinary_coulomb = topology.hamiltonian.clone();
    ordinary_coulomb.terms.clear();
    for lj in &mut ordinary_coulomb.pairwise.as_mut().unwrap().lj {
        lj.epsilon_kj_per_mol = 0.0;
    }
    results.insert(
        "ordinary_coulomb",
        ordinary_coulomb
            .evaluate_reference_in_cell(frame.positions(), frame.cell().unwrap())
            .unwrap()
            .energy_kj_per_mol,
    );
    results.insert("total", evaluation.energy_kj_per_mol);
    let expected = [
        ("bond", 53241.601562, 0.2),
        ("angle+urey_bradley", 10205.633789, 0.2),
        ("proper", 9061.344727, 0.2),
        ("harmonic_improper", 57.074810, 0.2),
        ("cmap", -2430.622070, 0.2),
        ("lj14", 12424.369141, 0.2),
        ("coulomb14", 119258.734375, 0.2),
        ("ordinary_lj", 22951.541016, 0.2),
        ("ordinary_coulomb", -134598.078125, 5.0),
        ("total", 90171.599225, 5.0),
    ];
    let angle_ub = results["angle"] + results["urey_bradley"];
    for (name, reference, tolerance) in expected {
        let actual = if name == "angle+urey_bradley" {
            angle_ub
        } else {
            results[name]
        };
        assert!(
            (actual - reference).abs() <= tolerance,
            "{name}: SDK {actual:.6}, GROMACS {reference:.6}, tolerance {tolerance}"
        );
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
fn reads_ff14sb_protein_with_leap_improper_ordering() {
    let directory = fixture_directory();
    let topology = GromacsTopologyReader::read_path(
        directory.join("ff14sb-ubq.top"),
        GromacsReadOptions::default(),
    )
    .unwrap();
    assert_eq!(topology.structure.atoms.len(), 1231);
    assert_eq!(topology.topology.bonds.len(), 1237);
    assert_eq!(topology.topology.angles.len(), 2257);
    let impropers = topology
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralPeriodic {
                atoms,
                kind: mol_model::DihedralKind::Improper,
                ..
            } => Some(atoms.map(|atom| atom.index())),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(impropers.len(), 216);
    assert!(impropers.contains(&[4, 19, 17, 18]));
    assert!(impropers.contains(&[63, 71, 62, 59]));
    assert!(impropers.contains(&[67, 71, 69, 70]));

    let frame = read_gro(&directory.join("ff14sb-ubq.gro"));
    let mut improper_only = topology.hamiltonian.clone();
    improper_only.terms.retain(|term| {
        matches!(
            term,
            PotentialTerm::DihedralPeriodic {
                kind: mol_model::DihedralKind::Improper,
                ..
            }
        )
    });
    improper_only.pairwise = None;
    let energy = improper_only
        .evaluate_reference(frame.positions())
        .unwrap()
        .energy_kj_per_mol;
    assert!((energy - 30.936341338458).abs() < 1.0e-9, "{energy}");
}

#[test]
fn writer_accepts_settle_constraints_without_structure_bonds() {
    let directory = fixture_directory();
    let mut topology = GromacsTopologyReader::read_path(
        directory.join("solvated.top"),
        GromacsReadOptions::default(),
    )
    .unwrap();
    topology
        .apply_mdp(&GromacsMdp::read_path(directory.join("solvated.mdp")).unwrap())
        .unwrap();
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
    let summary = GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    let text = fs::read_to_string(&top).unwrap();
    assert!(text.contains("[ settles ]"));
    assert!(!text.contains("[ constraints ]"));
    assert!(summary
        .warnings
        .iter()
        .any(|warning| warning.contains("maximum constraint length deviation")));
    let reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    assert_eq!(reread.structure.atoms.len(), 1107);
    assert_eq!(reread.topology.constraints.len(), 855);
    assert_eq!(reread.topology.bonds.len(), 254);
}

#[test]
fn writer_omits_bonds_converted_to_constraints() {
    let mut topology = read_fixture();
    let temp = tempfile::tempdir().unwrap();
    let mdp_path = temp.path().join("h-bonds.mdp");
    fs::write(
        &mdp_path,
        "pbc = xyz\ncoulombtype = Cut-off\nrvdw = 1.0\nrcoulomb = 1.0\nvdw-modifier = None\ncoulomb-modifier = None\nconstraints = h-bonds\n",
    )
    .unwrap();
    topology
        .apply_mdp(&GromacsMdp::read_path(mdp_path).unwrap())
        .unwrap();
    let expected_constraints = topology.topology.constraints.len();
    let frame = read_gro(&fixture_directory().join("validation.gro"));
    let system = GromacsSystem {
        structure: topology.structure,
        topology: topology.topology,
        hamiltonian: topology.hamiltonian,
        cell: frame.cell().copied(),
        coordinates: Some(frame),
        system_name: Some("constrained writer".to_owned()),
    };
    let top = temp.path().join("constrained.top");
    let gro = temp.path().join("constrained.gro");
    let mdp = temp.path().join("constrained.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    let text = fs::read_to_string(&top).unwrap();
    assert!(text.contains("[ constraints ]"));
    assert!(!text.contains("[ bonds ]"));
    assert!(fs::read_to_string(&mdp)
        .unwrap()
        .contains("constraints = h-bonds"));
    let reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    assert_eq!(reread.topology.constraints.len(), expected_constraints);
}

#[test]
fn writer_preserves_interleaved_molecule_instances() {
    let text = "
[ defaults ]
1 2 yes 0.5 0.5
[ atomtypes ]
NA 11 22.9898 1.0 A 0.2 0.1
CL 17 35.45 -1.0 A 0.4 0.2
OW 8 15.999 -0.8 A 0.3 0.6
HW 1 1.008 0.4 A 0.0 0.0
[ moleculetype ]
NA 2
[ atoms ]
1 NA 1 NA NA 1 1.0 22.9898
[ moleculetype ]
CL 2
[ atoms ]
1 CL 1 CL CL 1 -1.0 35.45
[ moleculetype ]
SOL 3
[ atoms ]
1 OW 1 SOL OW 1 -0.8 15.999
2 HW 1 SOL HW1 1 0.4 1.008
3 HW 1 SOL HW2 1 0.4 1.008
[ bonds ]
1 2 1 0.09572 462750.4
1 3 1 0.09572 462750.4
[ angles ]
2 1 3 1 104.52 418.4
[ system ]
interleaved
[ molecules ]
NA 1
CL 1
NA 1
CL 1
SOL 1
SOL 1
";
    let mut topology = read_text(text).unwrap();
    let temp = tempfile::tempdir().unwrap();
    let mdp_path = temp.path().join("run.mdp");
    fs::write(
        &mdp_path,
        "pbc = xyz\ncoulombtype = Cut-off\nrvdw = 1.0\nrcoulomb = 1.0\nvdw-modifier = None\ncoulomb-modifier = None\nconstraints = none\n",
    )
    .unwrap();
    topology
        .apply_mdp(&GromacsMdp::read_path(mdp_path).unwrap())
        .unwrap();
    let mut frame = Frame::with_particle_count(10).unwrap();
    frame
        .set_positions((0..30).map(|index| index as f64 * 0.01).collect::<Vec<_>>())
        .unwrap();
    frame
        .set_cell(Some(
            mol_core::Cell::orthogonal([2.0; 3], [mol_core::Periodicity::Periodic; 3]).unwrap(),
        ))
        .unwrap();
    let system = GromacsSystem {
        structure: topology.structure,
        topology: topology.topology,
        hamiltonian: topology.hamiltonian,
        cell: frame.cell().copied(),
        coordinates: Some(frame),
        system_name: Some("interleaved".to_owned()),
    };
    let top = temp.path().join("interleaved.top");
    let gro = temp.path().join("interleaved.gro");
    let mdp = temp.path().join("written.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();

    let written = fs::read_to_string(&top).unwrap();
    let molecules = written.split("[ molecules ]").nth(1).unwrap().trim();
    assert_eq!(molecules, "M1 1\nM2 1\nM1 1\nM2 1\nM3 2");

    let reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    let before = system.hamiltonian.pairwise.as_ref().unwrap();
    let after = reread.hamiltonian.pairwise.as_ref().unwrap();
    assert_eq!(after.charges_e, before.charges_e);
    assert_eq!(after.type_indexes, before.type_indexes);
    for (index, atom) in system.structure.atoms.iter().enumerate() {
        assert_eq!(reread.structure.atoms[index].mass, atom.mass);
        assert_eq!(reread.structure.atoms[index].name, atom.name);
        let before_lj = before
            .lj_parameters(before.type_indexes[index], before.type_indexes[index])
            .unwrap();
        let after_lj = after
            .lj_parameters(after.type_indexes[index], after.type_indexes[index])
            .unwrap();
        assert_eq!(before_lj, after_lj);
    }

    let order = [0, 2, 4, 6, 1, 3, 5, 7, 8, 9].map(AtomId::from_raw);
    let sliced = SystemSlicer::slice(
        &SliceInput {
            structure: &system.structure,
            topology: &system.topology,
            hamiltonian: &system.hamiltonian,
            cell: system.cell,
            frame: system.coordinates.as_ref(),
        },
        &order,
        SliceOptions::default(),
    )
    .unwrap();
    let noncontiguous = GromacsSystem {
        structure: sliced.system.structure,
        topology: sliced.system.topology,
        hamiltonian: sliced.system.hamiltonian,
        cell: sliced.system.cell,
        coordinates: sliced.system.frame,
        system_name: Some("noncontiguous".to_owned()),
    };
    let error = GromacsSystemWriter::write_paths(
        temp.path().join("bad.top"),
        temp.path().join("bad.gro"),
        temp.path().join("bad.mdp"),
        &noncontiguous,
    )
    .unwrap_err();
    assert!(error.to_string().contains("contiguous"), "{error}");
}

#[test]
fn writer_uses_topology_cell_when_coordinates_match_within_file_precision() {
    let mut system = gromacs_system();
    system.cell = Some(
        mol_core::Cell::orthogonal([6.06149; 3], [mol_core::Periodicity::Periodic; 3]).unwrap(),
    );
    system
        .coordinates
        .as_mut()
        .unwrap()
        .set_cell(Some(
            mol_core::Cell::orthogonal([6.06151; 3], [mol_core::Periodicity::Periodic; 3]).unwrap(),
        ))
        .unwrap();
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("cell.top");
    let gro = temp.path().join("cell.gro");
    let mdp = temp.path().join("cell.mdp");
    let summary = GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    assert!(summary
        .warnings
        .iter()
        .any(|warning| warning.contains("using the topology cell")));
    let text = fs::read_to_string(&gro).unwrap();
    let box_values = text
        .lines()
        .last()
        .unwrap()
        .split_whitespace()
        .collect::<Vec<_>>();
    assert_eq!(&box_values[..3], &["6.061", "6.061", "6.061"]);
}

/// Two united-atom butanes. `FUNC` is the function of their dihedral.
const BUTANES: &str = r#"[ defaults ]
1 3 yes 0.5 0.5
[ atomtypes ]
CT CT 6 12.011 0.0 A 0.35 0.276144
CM CM 6 12.011 0.0 A 0.30 0.4
[ bondtypes ]
CT CT 1 0.153 200000
[ angletypes ]
CT CT CT 1 112.0 400
[ dihedraltypes ]
X  CT CT X  3 1.0 2.0 3.0 0.5 -1.5 0.25
CT CT CT CT 5 -7.1 0.8 12.3 -2.2
[ moleculetype ]
BUT 3
[ atoms ]
1 CT 1 BUT C1 1 0.1 12.011
2 CT 1 BUT C2 1 -0.1 12.011
3 CT 1 BUT C3 1 -0.1 12.011
4 CT 1 BUT C4 1 0.1 12.011
[ bonds ]
1 2 1
2 3 1
3 4 1
[ angles ]
1 2 3 1
2 3 4 1
[ pairs ]
1 4 1
[ dihedrals ]
1 2 3 4 FUNC
#ifdef POSRES
[ position_restraints ]
1 1 1000 500 POSZ
4 1 0 0 300
#endif
[ system ]
butane
[ molecules ]
BUT 2
"#;

const BUTANE_POSITIONS: [f64; 24] = [
    1.000, 1.000, 1.000, 1.150, 1.010, 1.000, 1.200, 1.150, 1.020, 1.150, 1.230, 1.140, 2.000,
    1.500, 2.900, 2.150, 1.510, 2.900, 2.200, 1.650, 2.920, 2.250, 1.660, 2.980,
];

fn read_butanes(function: &str, defines: &[(&str, &str)]) -> mol_io::GromacsTopology {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("butanes.top");
    fs::write(&path, BUTANES.replace("FUNC", function)).unwrap();
    let mut options = GromacsReadOptions::new(directory.path());
    options.defines = defines
        .iter()
        .map(|(name, value)| ((*name).to_owned(), (*value).to_owned()))
        .collect();
    GromacsTopologyReader::read_path(&path, options).unwrap()
}

/// Energy of the terms that `keep` accepts.
fn partial_energy(
    topology: &mol_io::GromacsTopology,
    keep: impl Fn(&PotentialTerm) -> bool,
) -> f64 {
    let mut hamiltonian = topology.hamiltonian.clone();
    hamiltonian.pairwise = None;
    hamiltonian.terms.retain(keep);
    hamiltonian
        .evaluate_reference(&BUTANE_POSITIONS)
        .unwrap()
        .energy_kj_per_mol
}

fn is_ryckaert_bellemans(term: &PotentialTerm) -> bool {
    matches!(term, PotentialTerm::DihedralRyckaertBellemans { .. })
}

/// Energies of `gmx mdrun`, which prints six digits.
#[test]
fn ryckaert_bellemans_and_fourier_dihedrals_match_gromacs() {
    for (function, expected) in [
        ("3 1.0 2.0 3.0 0.5 -1.5 0.25", 3.61704),
        ("5 -7.1 0.8 12.3 -2.2", 2.39914),
        ("3", 2.39914),
        ("5", 2.39914),
    ] {
        let topology = read_butanes(function, &[]);
        assert_eq!(count_terms(&topology, is_ryckaert_bellemans), 2);
        assert_eq!(topology.topology.dihedrals.len(), 2);
        let energy = partial_energy(&topology, is_ryckaert_bellemans);
        assert!((energy - expected).abs() < 1.0e-5, "{function}: {energy}");
    }
    for text in ["3 1.0 2.0 3.0", "5 1.0 2.0 3.0"] {
        let error = read_text(&BUTANES.replace("FUNC", text)).unwrap_err();
        assert!(error.to_string().contains("parameters"), "{error}");
    }
}

#[test]
fn position_restraints_follow_the_defines_and_the_reference() {
    assert!(read_butanes("3", &[]).position_restraints.is_empty());

    let directory = tempfile::tempdir().unwrap();
    let mdp = directory.path().join("run.mdp");
    fs::write(&mdp, "define = -DPOSRES -DPOSZ=250\n").unwrap();
    let defines = GromacsMdp::read_path(&mdp).unwrap().defines().unwrap();
    let defines = defines
        .iter()
        .map(|(name, value)| (name.as_str(), value.as_str()))
        .collect::<Vec<_>>();
    assert_eq!(defines, [("POSRES", ""), ("POSZ", "250")]);
    let mut topology = read_butanes("3", &defines);
    let restraints = &topology.position_restraints;
    assert_eq!(restraints.len(), 4);
    assert_eq!(restraints[2].atom.index(), 4);
    assert_eq!(
        restraints[2].potential,
        GromacsRestraintPotential::Harmonic {
            force_constants_kj_per_mol_nm2: [1000.0, 500.0, 250.0]
        }
    );

    assert!(topology.apply_position_restraints(&[0.0; 3]).is_err());
    let mut reference = BUTANE_POSITIONS;
    reference[..3].copy_from_slice(&[1.020, 0.970, 1.010]);
    reference[11] = 1.100;
    // GROMACS had 0.030 in a cell of 3 nm and used the nearest image.
    reference[12..15].copy_from_slice(&[2.010, 1.520, 3.030]);
    topology.apply_position_restraints(&reference).unwrap();
    assert!(topology.position_restraints.is_empty());
    let energy = partial_energy(&topology, |term| {
        matches!(term, PotentialTerm::PositionRestraint { .. })
    });
    assert!((energy - 2.93999).abs() < 2.0e-5, "{energy}");

    fs::write(&mdp, "define = POSRES\n").unwrap();
    assert!(GromacsMdp::read_path(&mdp).unwrap().defines().is_err());
    let other = BUTANES.replace("4 1 0 0 300", "4 3 1 0.1 300");
    let other = other
        .replace("#ifdef POSRES", "#ifndef POSRES")
        .replace("FUNC", "3")
        .replace("POSZ", "250");
    let error = read_text(&other).unwrap_err().to_string();
    assert!(error.contains("restraint"), "{error}");
}

#[test]
fn flat_bottom_restraints_round_trip_in_every_geometry() {
    let directory = tempfile::tempdir().unwrap();
    let x = [true, false, false];
    let z_cylinder = [true, true, false];
    for (geometry, written, axes) in [
        (1, 1, [true; 3]),
        (2, 8, z_cylinder),
        (3, 3, x),
        (4, 4, [false, true, false]),
        (5, 5, [false, false, true]),
        (6, 6, [false, true, true]),
        (7, 7, [true, false, true]),
        (8, 8, z_cylinder),
    ] {
        for radius in [0.1, -0.2] {
            let text = BUTANES
                .replace("4 1 0 0 300", &format!("4 2 {geometry} {radius} 300"))
                .replace("#ifdef POSRES", "#ifndef POSRES")
                .replace("FUNC", "3")
                .replace("POSZ", "250");
            let mut topology = read_text(&text).unwrap();
            topology
                .apply_position_restraints(&BUTANE_POSITIONS)
                .unwrap();
            let flat = |topology: &mol_io::GromacsTopology| {
                topology
                    .hamiltonian
                    .terms
                    .iter()
                    .filter_map(|term| match term {
                        PotentialTerm::FlatBottomRestraint {
                            atoms,
                            axes,
                            radius_nm,
                            inverted,
                            force_constant_kj_per_mol_nm2,
                            ..
                        } => Some((
                            atoms[0].index(),
                            *axes,
                            *radius_nm,
                            *inverted,
                            *force_constant_kj_per_mol_nm2,
                        )),
                        _ => None,
                    })
                    .collect::<Vec<_>>()
            };
            let expected = [3, 7].map(|atom| (atom, axes, f64::abs(radius), radius < 0.0, 300.0));
            assert_eq!(flat(&topology), expected, "{geometry} {radius}");

            topology.hamiltonian.settings = gromacs_system().hamiltonian.settings;
            let mut frame = Frame::new(BUTANE_POSITIONS.to_vec()).unwrap();
            let cell = Cell::orthogonal([3.0; 3], [Periodicity::Periodic; 3]).unwrap();
            frame.set_cell(Some(cell)).unwrap();
            let name = |extension| {
                directory
                    .path()
                    .join(format!("{geometry}{radius}.{extension}"))
            };
            GromacsSystemWriter::write_paths(
                name("top"),
                name("gro"),
                name("mdp"),
                &GromacsSystem {
                    structure: topology.structure.clone(),
                    topology: topology.topology.clone(),
                    hamiltonian: topology.hamiltonian.clone(),
                    cell: Some(cell),
                    coordinates: Some(frame),
                    system_name: None,
                },
            )
            .unwrap();
            let text = fs::read_to_string(name("top")).unwrap();
            assert!(
                text.contains(&format!("4 2 {written} {radius} 300\n")),
                "{text}"
            );
            let mut reread =
                GromacsTopologyReader::read_path(name("top"), GromacsReadOptions::default())
                    .unwrap();
            reread.apply_position_restraints(&BUTANE_POSITIONS).unwrap();
            assert_eq!(flat(&reread), expected);
        }
    }
}

#[test]
fn writer_round_trips_ryckaert_bellemans_dihedrals_and_restraints() {
    let mut topology = read_butanes("3", &[("POSRES", ""), ("POSZ", "250")]);
    topology
        .apply_position_restraints(&BUTANE_POSITIONS)
        .unwrap();
    // One molecule loses a restraint, so the two need their own molecule types.
    let last = topology
        .hamiltonian
        .terms
        .iter()
        .rposition(|term| matches!(term, PotentialTerm::PositionRestraint { .. }))
        .unwrap();
    topology.hamiltonian.terms.remove(last);
    topology.hamiltonian.settings = gromacs_system().hamiltonian.settings;
    let mut frame = Frame::new(BUTANE_POSITIONS.to_vec()).unwrap();
    let cell = Cell::orthogonal([3.0; 3], [Periodicity::Periodic; 3]).unwrap();
    frame.set_cell(Some(cell)).unwrap();
    let system = GromacsSystem {
        structure: topology.structure.clone(),
        topology: topology.topology.clone(),
        hamiltonian: topology.hamiltonian.clone(),
        cell: Some(cell),
        coordinates: Some(frame),
        system_name: None,
    };
    let directory = tempfile::tempdir().unwrap();
    let paths = ["out.top", "out.gro", "out.mdp"].map(|name| directory.path().join(name));
    let summary =
        GromacsSystemWriter::write_paths(&paths[0], &paths[1], &paths[2], &system).unwrap();
    assert_eq!(summary.molecule_types, 2);
    let mut reread =
        GromacsTopologyReader::read_path(&paths[0], GromacsReadOptions::default()).unwrap();
    assert_eq!(reread.position_restraints.len(), 3);
    reread.apply_position_restraints(&BUTANE_POSITIONS).unwrap();
    let parameters = |topology: &mol_io::GromacsTopology| {
        topology
            .hamiltonian
            .terms
            .iter()
            .filter_map(|term| match term {
                PotentialTerm::DihedralRyckaertBellemans {
                    atoms,
                    coefficients_kj_per_mol,
                    ..
                } => Some((atoms.to_vec(), coefficients_kj_per_mol.to_vec())),
                PotentialTerm::PositionRestraint {
                    atoms,
                    force_constants_kj_per_mol_nm2,
                    ..
                } => Some((atoms.to_vec(), force_constants_kj_per_mol_nm2.to_vec())),
                _ => None,
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(parameters(&reread), parameters(&topology));
}

/// The water files of GROMACS switch between SETTLE and terms whose B state
/// repeats the A state.
#[test]
fn flexible_water_is_read_when_the_macro_is_defined() {
    let water = r#"[ defaults ]
1 2 no 1 1
[ atomtypes ]
OW 15.9994 0.0 A 0.315 0.636
HW 1.008 0.0 A 0.0 0.0
[ moleculetype ]
SOL 2
[ atoms ]
1 OW 1 SOL OW 1 -0.834 15.9994
2 HW 1 SOL HW1 1 0.417 1.008
3 HW 1 SOL HW2 1 0.417 1.008
#ifndef FLEXIBLE
[ settles ]
1 1 0.09572 0.15139
[ exclusions ]
1 2 3
2 3
#else
[ bonds ]
1 2 1 0.09572 502416.0 0.09572 502416
1 3 1 0.09572 502416.0 0.09572 502416
[ angles ]
2 1 3 1 104.52 628.02 104.52 628.02
#endif
[ system ]
water
[ molecules ]
SOL 1
"#;
    let rigid = read_text(water).unwrap();
    assert_eq!(rigid.topology.constraints.len(), 3);
    let flexible = read_text(&format!("#define FLEXIBLE\n{water}")).unwrap();
    assert!(flexible.topology.constraints.is_empty());
    assert_eq!(flexible.topology.bonds.len(), 2);
    assert_eq!(flexible.topology.angles.len(), 1);
    for (from, to) in [
        ("0.09572 502416\n", "0.1 502416\n"),
        ("104.52 628.02\n", "104.52 600\n"),
    ] {
        let text = water.replacen(from, to, 1);
        assert_ne!(text, water);
        let error = read_text(&format!("#define FLEXIBLE\n{text}")).unwrap_err();
        assert!(error.to_string().contains("B states"), "{error}");
    }
}

#[test]
fn pairs_must_replace_the_ordinary_interaction() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("pairs.top");
    let read = |nrexcl: u32, pair: &str, exclusions: &str| {
        fs::write(
            &path,
            format!(
                "[ defaults ]\n1 2 no 1.0 1.0\n\
                 [ atomtypes ]\nC C 12.0 0.0 A 0.34 0.4\n\
                 [ moleculetype ]\nchain {nrexcl}\n\
                 [ atoms ]\n1 C 1 MOL C1 1 0.1 12.0\n2 C 1 MOL C2 2 -0.1 12.0\n3 C 1 MOL C3 3 0.0 12.0\n\
                 4 C 1 MOL C4 4 0.2 12.0\n5 C 1 MOL C5 5 -0.2 12.0\n\
                 [ bonds ]\n1 2 1 0.15 1000\n2 3 1 0.15 1000\n3 4 1 0.15 1000\n4 5 1 0.15 1000\n\
                 [ pairs ]\n{pair} 1 0.3 0.2\n\
                 {exclusions}\n\
                 [ system ]\ntest\n[ molecules ]\nchain 1\n"
            ),
        )
        .unwrap();
        GromacsTopologyReader::read_path(&path, GromacsReadOptions::default())
    };
    assert_eq!(read(3, "1 4", "").unwrap().topology.exceptions.len(), 1);
    // Four bonds apart: fine once excluded, otherwise GROMACS adds both.
    let system = read(3, "1 5", "[ exclusions ]\n1 5").unwrap();
    assert_eq!(system.topology.exceptions.len(), 1);
    assert!(read(3, "1 5", "").is_err());
    assert!(read(2, "1 4", "").is_err());
}

#[test]
fn a_pair_without_a_function_is_an_error() {
    let text = BUTANES.replace("[ pairs ]\n1 4 1", "[ pairs ]\n1 4");
    let text = text.replace("FUNC", "3");
    assert!(read_text(&text)
        .unwrap_err()
        .to_string()
        .contains("[pairs]"));
}

const DIHEDRAL_TABLE: &str = "\
# angle, energy, force
-180 1 -0.05
-120 3.5 0.02
-60 -2 0.1
0 4 -0.03
60 0.5 0.07
120 -1.5 -0.04
180 1 -0.05
";

/// Butanes whose dihedral takes its parameters from `[ dihedraltypes ]`.
fn tabulated_butanes(line: &str) -> String {
    BUTANES
        .replace("[ moleculetype ]", "CT CT CT CT 8 3 -1.5\n[ moleculetype ]")
        .replace("1 2 3 4 FUNC", line)
}

/// The energy is that of GROMACS 2026.3 for the same files.
#[test]
fn tabulated_dihedrals_match_gromacs_and_round_trip() {
    let directory = tempfile::tempdir().unwrap();
    let path = |name: &str| directory.path().join(name);
    fs::write(path("table_d3.xvg"), DIHEDRAL_TABLE).unwrap();
    let read = GromacsDihedralTable::read_path(path("table_d3.xvg")).unwrap();
    assert!(read.number == 3 && read.warnings.is_empty());
    let tables = BTreeMap::from([(1, read.table.clone()), (3, read.table.clone())]);
    let is_tabulated =
        |term: &PotentialTerm| matches!(term, PotentialTerm::DihedralTabulated { .. });

    let mut topology = read_text(&tabulated_butanes("4 3 2 1 8")).unwrap();
    assert_eq!(topology.tabulated_dihedrals.len(), 2);
    let missing = topology.apply_dihedral_tables(&BTreeMap::new());
    assert!(missing.unwrap_err().to_string().contains("_d3.xvg"));
    topology.apply_dihedral_tables(&tables).unwrap();
    assert!(topology.tabulated_dihedrals.is_empty());
    // Only the table in use is kept.
    assert_eq!(
        topology.hamiltonian.torsion_tables,
        std::slice::from_ref(&read.table)
    );
    let energy = partial_energy(&topology, is_tabulated);
    // GROMACS finds the angles in single precision, which changes the sixth digit.
    assert!((energy - 0.421206).abs() < 2.0e-5, "{energy}");

    // The explicit parameters, also with an equal B state, take part with their scale.
    for (line, scale) in [("1 2 3 4 8 3 3", -2.0), ("1 2 3 4 8 3 0.75 3 0.75", -0.5)] {
        let mut topology = read_text(&tabulated_butanes(line)).unwrap();
        topology.apply_dihedral_tables(&tables).unwrap();
        let scaled = partial_energy(&topology, is_tabulated);
        assert!((scaled - scale * energy).abs() < 1.0e-12, "{line}");
    }
    for line in ["1 2 3 4 8 3", "1 2 3 4 8 3 1 3 2", "1 2 3 4 8 0.5 1"] {
        assert!(read_text(&tabulated_butanes(line)).is_err(), "{line}");
    }
    // grompp applies no wildcards to this function.
    let wildcard = tabulated_butanes("1 2 3 4 8").replace("CT CT CT CT 8", "X CT CT X 8");
    assert!(read_text(&wildcard).is_err());

    topology.hamiltonian.settings = gromacs_system().hamiltonian.settings;
    let cell = Cell::orthogonal([3.0; 3], [Periodicity::Periodic; 3]).unwrap();
    let mut frame = Frame::new(BUTANE_POSITIONS.to_vec()).unwrap();
    frame.set_cell(Some(cell)).unwrap();
    let mut hamiltonian = topology.hamiltonian.clone();
    hamiltonian
        .terms
        .retain(|term| !matches!(term, PotentialTerm::PositionRestraint { .. }));
    GromacsSystemWriter::write_paths(
        path("out.top"),
        path("out.gro"),
        path("out.mdp"),
        &GromacsSystem {
            structure: topology.structure.clone(),
            topology: topology.topology.clone(),
            hamiltonian: hamiltonian.clone(),
            cell: Some(cell),
            coordinates: Some(frame),
            system_name: None,
        },
    )
    .unwrap();
    GromacsDihedralTable::write_path(path("out_d0.xvg"), &hamiltonian.torsion_tables[0]).unwrap();
    let written = fs::read_to_string(path("out.top")).unwrap();
    assert!(written.contains(" 8 0 -1.5\n"), "{written}");
    let mut reread =
        GromacsTopologyReader::read_path(path("out.top"), GromacsReadOptions::default()).unwrap();
    let table = GromacsDihedralTable::read_path(path("out_d0.xvg")).unwrap();
    reread
        .apply_dihedral_tables(&BTreeMap::from([(table.number, table.table)]))
        .unwrap();
    assert!((partial_energy(&reread, is_tabulated) - energy).abs() < 1.0e-12);
}
