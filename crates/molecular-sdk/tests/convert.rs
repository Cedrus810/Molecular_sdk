#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::fs::File;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use molecular_sdk::{
    load_system, prepare_conversion, write_prepared_system, AmberSystemReader, ConversionOptions,
    ConversionPolicy, GroReader, GromacsMdp, GromacsMethod, GromacsReadOptions,
    GromacsTopologyReader, LoadedSystem, LossKind, OpenMMReadOptions, OpenMMSystem,
    OpenMMSystemReader, OpenMMSystemWriter, OpenMmMethod, ReadStatus, SystemFormat,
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
    reread.apply_mdp(&GromacsMdp::read_path(&mdp).unwrap());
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
