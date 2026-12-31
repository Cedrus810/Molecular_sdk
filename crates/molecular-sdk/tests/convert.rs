#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use molecular_sdk::{
    cell_from_lengths_angles, load_system, merge_systems, prepare_conversion, slice_system,
    write_prepared_system, AmberSystemReader, AtomId, ConversionOptions, ConversionPolicy,
    GroReader, GromacsMdp, GromacsMethod, GromacsReadOptions, GromacsTopologyReader, Length,
    LoadedSystem, LongRangeElectrostatics, LossKind, MergeOptions, OpenMMReadOptions, OpenMMSystem,
    OpenMMSystemReader, OpenMMSystemWriter, OpenMmMethod, ReadStatus, SliceOptions, SystemFormat,
    SystemLoadOptions, TrajectoryReader,
};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
}

fn approved_policy() -> ConversionPolicy {
    ConversionPolicy::default()
        .allow_loss(LossKind::StructuralMetadata)
        .allow_loss(LossKind::BondOrders)
        .allow_loss(LossKind::DihedralKind)
}

#[test]
fn amber_to_openmm_executes_and_round_trips_coordinates() {
    let loaded = load_system(
        &fixture("amber/ala-dipeptide.prmtop"),
        Some(&fixture("amber/ala-dipeptide.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    let prepared = prepare_conversion(
        loaded,
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions {
            policy: approved_policy(),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(prepared.plan.execution_ready);
    assert_eq!(
        prepared.plan.status,
        molecular_sdk::PlanStatus::ReadyWithApprovedLosses
    );

    let temp = tempfile::tempdir().unwrap();
    let xml = temp.path().join("alanine.xml");
    let gro = temp.path().join("alanine.gro");
    write_prepared_system(&prepared, &xml, Some(&gro), None).unwrap();

    let reread = OpenMMSystemReader::read_path(&xml, OpenMMReadOptions::default()).unwrap();
    assert_eq!(reread.structure.atoms.len(), 22);
    assert_eq!(
        reread.hamiltonian.settings.boundary,
        molecular_sdk::BoundaryCondition::NonPeriodic
    );
    assert_eq!(
        reread.hamiltonian.settings.long_range_electrostatics,
        molecular_sdk::LongRangeElectrostatics::None
    );

    let mut reader = GroReader::new(BufReader::new(File::open(&gro).unwrap()));
    let mut frame = molecular_sdk::Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert_eq!(frame.particle_count(), 22);
    assert!(frame.cell().is_some());

    let positions = prepared.loaded.coordinates.as_ref().unwrap().positions();
    let before = prepared
        .loaded
        .hamiltonian
        .evaluate_reference(positions)
        .unwrap();
    let after = reread.hamiltonian.evaluate_reference(positions).unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-6);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-6);
    }
}

#[test]
fn blocked_plan_does_not_create_output() {
    let loaded = load_system(
        &fixture("amber/ala-dipeptide.prmtop"),
        Some(&fixture("amber/ala-dipeptide.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    let prepared = prepare_conversion(
        loaded,
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions::default(),
    )
    .unwrap();
    assert!(!prepared.plan.execution_ready);
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("blocked.xml");
    assert!(write_prepared_system(&prepared, &output, None, None).is_err());
    assert!(!output.exists());
}

#[test]
fn separate_coordinate_output_suppresses_coordinate_loss() {
    let loaded = load_system(
        &fixture("amber/ala-dipeptide.prmtop"),
        Some(&fixture("amber/ala-dipeptide.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    let blocked = prepare_conversion(
        loaded.clone(),
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions {
            policy: approved_policy(),
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(blocked
        .plan
        .losses
        .iter()
        .any(|loss| loss.kind == LossKind::Coordinates && !loss.approved));

    let ready = prepare_conversion(
        loaded,
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions {
            policy: approved_policy(),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(ready.plan.execution_ready);
    assert!(!ready
        .plan
        .losses
        .iter()
        .any(|loss| loss.kind == LossKind::Coordinates));
}

#[test]
fn periodic_amber_requires_an_explicit_openmm_method() {
    let loaded = load_system(
        &fixture("amber/solvated.prmtop"),
        Some(&fixture("amber/solvated.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    assert!(prepare_conversion(
        loaded.clone(),
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions::default()
    )
    .is_err());

    let prepared = prepare_conversion(
        loaded,
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions {
            policy: approved_policy(),
            openmm_method: Some(OpenMmMethod::ReactionField),
            gromacs_method: None,
            cutoff_nm: Some(0.9),
            rf_dielectric: Some(78.3),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(prepared.plan.execution_ready);
    assert_eq!(
        prepared.loaded.hamiltonian.settings.boundary,
        molecular_sdk::BoundaryCondition::Periodic
    );
}

#[test]
fn amber_to_gromacs_executes_and_round_trips() {
    let loaded = load_system(
        &fixture("amber/solvated.prmtop"),
        Some(&fixture("amber/solvated.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    let prepared = prepare_conversion(
        loaded,
        SystemFormat::GromacsTopology,
        &ConversionOptions {
            policy: ConversionPolicy::default().allow_loss(LossKind::BondOrders),
            gromacs_method: Some(GromacsMethod::Cutoff),
            cutoff_nm: Some(0.9),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(prepared.plan.execution_ready);
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("solvated.top");
    let gro = temp.path().join("solvated.gro");
    let mdp = temp.path().join("solvated.mdp");
    let summary = write_prepared_system(&prepared, &top, Some(&gro), Some(&mdp)).unwrap();
    assert!(summary
        .warnings
        .iter()
        .any(|warning| warning.contains("rounded")));

    let mut reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    reread
        .apply_mdp(&GromacsMdp::read_path(&mdp).unwrap())
        .unwrap();
    let mut reader = GroReader::new(BufReader::new(File::open(&gro).unwrap()));
    let mut frame = molecular_sdk::Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert_eq!(reread.structure.atoms.len(), 1546);
    assert_eq!(reread.topology.exceptions.len(), 41);
    assert_eq!(
        reread.hamiltonian.settings,
        prepared.loaded.hamiltonian.settings
    );

    let positions = frame
        .positions()
        .iter()
        .map(|value| f64::from(*value as f32))
        .collect::<Vec<_>>();
    let before = prepared
        .loaded
        .hamiltonian
        .evaluate_reference_in_cell(&positions, frame.cell().unwrap())
        .unwrap();
    let after = reread
        .hamiltonian
        .evaluate_reference_in_cell(&positions, frame.cell().unwrap())
        .unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-6);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-6);
    }
}

#[test]
fn openmm_to_amber_executes_with_derived_metadata() {
    let amber = AmberSystemReader::read_paths(
        fixture("amber/ala-dipeptide.prmtop"),
        fixture("amber/ala-dipeptide.inpcrd"),
        Default::default(),
    )
    .unwrap();
    let mut openmm = OpenMMSystem {
        structure: amber.topology.structure.clone(),
        topology: amber.topology.topology.clone(),
        hamiltonian: amber.topology.hamiltonian.clone(),
        cell: None,
        warnings: Vec::new(),
        force_types: Vec::new(),
    };
    openmm.hamiltonian.settings.boundary = molecular_sdk::BoundaryCondition::NonPeriodic;
    openmm.hamiltonian.settings.long_range_electrostatics =
        molecular_sdk::LongRangeElectrostatics::None;
    openmm.hamiltonian.settings.cutoff = None;
    let temp = tempfile::tempdir().unwrap();
    let xml = temp.path().join("chain.xml");
    OpenMMSystemWriter::write_path(&xml, &openmm).unwrap();
    let system = OpenMMSystemReader::read_path(&xml, OpenMMReadOptions::default()).unwrap();
    let loaded = LoadedSystem {
        source: SystemFormat::OpenMmSystemXml,
        structure: system.structure,
        topology: system.topology,
        hamiltonian: system.hamiltonian,
        cell: system.cell,
        coordinates: Some(amber.coordinates.frame.clone()),
        warnings: system.warnings,
    };
    let prepared = prepare_conversion(
        loaded,
        SystemFormat::AmberPrmtopInpcrd,
        &ConversionOptions {
            policy: ConversionPolicy::default().allow_losses([
                LossKind::StructuralMetadata,
                LossKind::BondOrders,
                LossKind::TopologyClassification,
                LossKind::RunSettings,
            ]),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(prepared.plan.execution_ready);
    let prmtop = temp.path().join("roundtrip.prmtop");
    let inpcrd = temp.path().join("roundtrip.inpcrd");
    write_prepared_system(&prepared, &prmtop, Some(&inpcrd), None).unwrap();
    let roundtrip = AmberSystemReader::read_paths(&prmtop, &inpcrd, Default::default()).unwrap();
    assert_eq!(roundtrip.topology.structure.atoms.len(), 22);
    let positions = roundtrip.coordinates.frame.positions();
    let before = amber
        .topology
        .hamiltonian
        .evaluate_reference(positions)
        .unwrap();
    let after = roundtrip
        .topology
        .hamiltonian
        .evaluate_reference(positions)
        .unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-6);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-6);
    }
}

#[test]
fn gromacs_to_amber_executes_and_round_trips() {
    let loaded = load_system(
        &fixture("amber/ala-dipeptide.prmtop"),
        Some(&fixture("amber/ala-dipeptide.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    let gromacs = prepare_conversion(
        loaded,
        SystemFormat::GromacsTopology,
        &ConversionOptions {
            policy: ConversionPolicy::default().allow_loss(LossKind::BondOrders),
            gromacs_method: Some(GromacsMethod::Cutoff),
            cutoff_nm: Some(0.9),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("source.top");
    let gro = temp.path().join("source.gro");
    let mdp = temp.path().join("source.mdp");
    write_prepared_system(&gromacs, &top, Some(&gro), Some(&mdp)).unwrap();
    let loaded = load_system(
        &top,
        Some(&gro),
        &SystemLoadOptions {
            mdp: Some(mdp),
            ..SystemLoadOptions::default()
        },
    )
    .unwrap();
    let amber = prepare_conversion(
        loaded,
        SystemFormat::AmberPrmtopInpcrd,
        &ConversionOptions {
            policy: ConversionPolicy::default().allow_losses([
                LossKind::StructuralMetadata,
                LossKind::BondOrders,
                LossKind::TopologyClassification,
                LossKind::RunSettings,
                LossKind::CoordinateMetadata,
            ]),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(amber.plan.execution_ready);
    let prmtop = temp.path().join("roundtrip.prmtop");
    let inpcrd = temp.path().join("roundtrip.inpcrd");
    write_prepared_system(&amber, &prmtop, Some(&inpcrd), None).unwrap();
    let roundtrip = AmberSystemReader::read_paths(&prmtop, &inpcrd, Default::default()).unwrap();
    assert_eq!(roundtrip.topology.structure.atoms.len(), 22);
    let positions = roundtrip.coordinates.frame.positions();
    let before = gromacs
        .loaded
        .hamiltonian
        .evaluate_reference(positions)
        .unwrap();
    let after = roundtrip
        .topology
        .hamiltonian
        .evaluate_reference(positions)
        .unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-6);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-6);
    }
}

#[test]
fn h_bond_constraints_are_explicit_and_default_amber_conversion_warns() {
    let loaded = load_system(
        &fixture("amber/solvated.prmtop"),
        Some(&fixture("amber/solvated.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    let hydrogen_bonds = loaded
        .topology
        .bonds
        .iter()
        .filter(|bond| {
            let first = &loaded.structure.atoms[bond.atoms[0].index()];
            let second = &loaded.structure.atoms[bond.atoms[1].index()];
            first.element.as_deref() == Some("H") || second.element.as_deref() == Some("H")
        })
        .count();
    assert!(hydrogen_bonds > 0);

    let flexible = prepare_conversion(
        loaded.clone(),
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions {
            policy: approved_policy(),
            openmm_method: Some(OpenMmMethod::ReactionField),
            cutoff_nm: Some(0.9),
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert!(flexible
        .warnings
        .iter()
        .any(|warning| { warning.contains("AMBER prmtop does not record constraints") }));
    assert_eq!(flexible.loaded.topology.constraints.len(), 0);

    let constrained = prepare_conversion(
        loaded,
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions {
            policy: approved_policy(),
            openmm_method: Some(OpenMmMethod::ReactionField),
            cutoff_nm: Some(0.9),
            constraints: molecular_sdk::ConstraintMode::HBonds,
            coordinates_preserved_separately: true,
            ..ConversionOptions::default()
        },
    )
    .unwrap();
    assert_eq!(
        constrained.loaded.topology.constraints.len(),
        hydrogen_bonds
    );
    assert!(!constrained
        .warnings
        .iter()
        .any(|warning| { warning.contains("no --constraints mode was selected") }));

    let temp = tempfile::tempdir().unwrap();
    let xml = temp.path().join("constrained.xml");
    let gro = temp.path().join("constrained.gro");
    write_prepared_system(&constrained, &xml, Some(&gro), None).unwrap();
    let reread = OpenMMSystemReader::read_path(&xml, OpenMMReadOptions::default()).unwrap();
    assert_eq!(reread.topology.constraints.len(), hydrogen_bonds);
}

#[test]
fn slice_then_merge_preserves_energy_and_forces_at_the_same_coordinates() {
    let mut loaded = load_system(
        &fixture("amber/solvated.prmtop"),
        Some(&fixture("amber/solvated.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    loaded.hamiltonian.settings.long_range_electrostatics =
        molecular_sdk::LongRangeElectrostatics::Cutoff;
    loaded.hamiltonian.settings.cutoff = Some(molecular_sdk::Length::new(0.9));
    let atom_count = loaded.structure.atoms.len();
    let protein = (0..22)
        .map(|index| molecular_sdk::AtomId::from_raw(index as u32))
        .collect::<Vec<_>>();
    let solvent = (22..atom_count)
        .map(|index| molecular_sdk::AtomId::from_raw(index as u32))
        .collect::<Vec<_>>();
    let (protein, _) = slice_system(&loaded, &protein, SliceOptions::default()).unwrap();
    let (solvent, _) = slice_system(&loaded, &solvent, SliceOptions::default()).unwrap();
    let (merged, _) = merge_systems(&[protein, solvent], &MergeOptions::default()).unwrap();
    let positions = loaded.coordinates.as_ref().unwrap().positions();
    let before = loaded
        .hamiltonian
        .evaluate_reference_in_cell(positions, loaded.cell.as_ref().unwrap())
        .unwrap();
    let after = merged
        .hamiltonian
        .evaluate_reference_in_cell(positions, merged.cell.as_ref().unwrap())
        .unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-8);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-8);
    }
}

/// Solvated alanine dipeptide with waters between its three residues.
fn interleaved_solvated_dipeptide() -> LoadedSystem {
    let mut loaded = load_system(
        &fixture("amber/solvated.prmtop"),
        Some(&fixture("amber/solvated.inpcrd")),
        &SystemLoadOptions::default(),
    )
    .unwrap();
    let settings = &mut loaded.hamiltonian.settings;
    settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    settings.cutoff = Some(Length::new(0.9));
    // ACE holds atoms 0-5, ALA 6-15, NME 16-21; every water has three atoms.
    let order = (0..6)
        .chain(22..52)
        .chain(6..16)
        .chain(52..55)
        .chain(16..22)
        .chain(55..loaded.structure.atoms.len() as u32)
        .map(AtomId::from_raw)
        .collect::<Vec<_>>();
    slice_system(&loaded, &order, SliceOptions::default())
        .unwrap()
        .0
}

fn section(prmtop: &str, flag: &str) -> Vec<i64> {
    let start = prmtop.find(&format!("%FLAG {flag}")).unwrap();
    prmtop[start..]
        .lines()
        .skip(2)
        .take_while(|line| !line.starts_with('%'))
        .flat_map(str::split_whitespace)
        .map(|value| value.parse().unwrap())
        .collect()
}

#[test]
fn split_molecules_are_joined_and_waters_marked_as_solvent() {
    let temp = tempfile::tempdir().unwrap();
    let options = ConversionOptions {
        policy: approved_policy().allow_loss(LossKind::RunSettings),
        gromacs_method: Some(GromacsMethod::Pme),
        cutoff_nm: Some(0.9),
        ..ConversionOptions::default()
    };
    let prepared = prepare_conversion(
        interleaved_solvated_dipeptide(),
        SystemFormat::AmberPrmtopInpcrd,
        &options,
    )
    .unwrap();
    // Position 6 of the interleaved system is a water, atom 36 is where ALA starts.
    let order = prepared.atom_order.as_ref().unwrap();
    assert_eq!(order[..8], [0, 1, 2, 3, 4, 5, 36, 37]);
    assert_eq!(order[22], 6);
    assert!(prepared
        .warnings
        .iter()
        .any(|text| text.contains("changed position")));
    let (prmtop, inpcrd) = (temp.path().join("a.prmtop"), temp.path().join("a.inpcrd"));
    write_prepared_system(&prepared, &prmtop, Some(&inpcrd), None).unwrap();

    // tleap wrote the original with the atoms in the restored order.
    let expected = AmberSystemReader::read_paths(
        fixture("amber/solvated.prmtop"),
        fixture("amber/solvated.inpcrd"),
        Default::default(),
    )
    .unwrap();
    let actual = AmberSystemReader::read_paths(&prmtop, &inpcrd, Default::default()).unwrap();
    assert_eq!(
        actual.coordinates.frame.positions(),
        expected.coordinates.frame.positions()
    );
    for (actual, expected) in actual
        .topology
        .charges_e
        .iter()
        .zip(&expected.topology.charges_e)
    {
        assert!((actual - expected).abs() < 1.0e-9);
    }
    let written = std::fs::read_to_string(&prmtop).unwrap();
    let tleap = std::fs::read_to_string(fixture("amber/solvated.prmtop")).unwrap();
    for flag in ["SOLVENT_POINTERS", "ATOMS_PER_MOLECULE"] {
        assert_eq!(section(&written, flag), section(&tleap, flag), "{flag}");
    }

    let gromacs = prepare_conversion(
        interleaved_solvated_dipeptide(),
        SystemFormat::GromacsTopology,
        &options,
    )
    .unwrap();
    assert_eq!(gromacs.atom_order, prepared.atom_order);
    write_prepared_system(
        &gromacs,
        &temp.path().join("a.top"),
        Some(&temp.path().join("a.gro")),
        Some(&temp.path().join("a.mdp")),
    )
    .unwrap();

    // OpenMM allows any order, so nothing moves.
    let openmm = prepare_conversion(
        interleaved_solvated_dipeptide(),
        SystemFormat::OpenMmSystemXml,
        &ConversionOptions {
            openmm_method: Some(OpenMmMethod::Pme),
            coordinates_preserved_separately: true,
            ..options
        },
    )
    .unwrap();
    assert!(openmm.atom_order.is_none());
}

#[test]
fn amber_output_states_every_kind_of_box() {
    let temp = tempfile::tempdir().unwrap();
    let octahedral = (-1.0_f64 / 3.0).acos();
    for (name, lengths, angles, kind) in [
        (
            "rectangular",
            [2.9, 3.2, 2.8],
            [90.0_f64.to_radians(); 3],
            1,
        ),
        ("octahedral", [3.4; 3], [octahedral; 3], 2),
        (
            "triclinic",
            [3.3, 3.4, 3.5],
            [80.0, 95.0, 70.0].map(f64::to_radians),
            3,
        ),
    ] {
        let mut loaded = interleaved_solvated_dipeptide();
        let cell = cell_from_lengths_angles(lengths, angles).unwrap();
        loaded.cell = Some(cell);
        let frame = loaded.coordinates.as_mut().unwrap();
        frame.set_cell(Some(cell)).unwrap();
        let prepared = prepare_conversion(
            loaded,
            SystemFormat::AmberPrmtopInpcrd,
            &ConversionOptions {
                policy: approved_policy().allow_loss(LossKind::RunSettings),
                ..ConversionOptions::default()
            },
        )
        .unwrap();
        let prmtop = temp.path().join(format!("{name}.prmtop"));
        let inpcrd = temp.path().join(format!("{name}.inpcrd"));
        write_prepared_system(&prepared, &prmtop, Some(&inpcrd), None).unwrap();
        let text = std::fs::read_to_string(&prmtop).unwrap();
        assert_eq!(section(&text, "POINTERS")[27], kind, "{name}");
        assert_eq!(section(&text, "SOLVENT_POINTERS"), [3, 509, 2], "{name}");
        let read = AmberSystemReader::read_paths(&prmtop, &inpcrd, Default::default()).unwrap();
        for (actual, expected) in read
            .topology
            .cell
            .unwrap()
            .vectors
            .iter()
            .flatten()
            .zip(cell.vectors.iter().flatten())
        {
            assert!(
                (actual - expected).abs() < 1.0e-6,
                "{name}: {actual} {expected}"
            );
        }
    }
}
