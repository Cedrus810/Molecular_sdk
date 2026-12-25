#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::path::{Path, PathBuf};

use mol_convert::{
    ConversionPlanner, ConversionPolicy, ConversionRequest, Equivalence, LossKind, PlanStatus,
    SystemFormat,
};
use mol_core::{AtomId, Frame, Length, Mass, NewAtom, Structure};
use mol_io::{AmberReadOptions, AmberSystemReader};
use mol_model::{
    BoundaryCondition, CombinationRule, ForceSwitch, Hamiltonian, LongRangeElectrostatics,
    NonbondedRules, PotentialSwitch, SimulationSettings, Topology,
};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/amber")
        .join(name)
}

fn base_request(target: SystemFormat) -> ConversionRequest {
    let system = AmberSystemReader::read_paths(
        fixture("chain.prmtop"),
        fixture("chain.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    ConversionRequest {
        source: SystemFormat::AmberPrmtopInpcrd,
        target,
        structure: system.topology.structure,
        topology: system.topology.topology,
        hamiltonian: system.topology.hamiltonian,
        cell: None,
        coordinates: None,
        coordinates_preserved_separately: false,
        policy: ConversionPolicy::default(),
    }
}

fn nonperiodic_settings() -> SimulationSettings {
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

#[test]
fn semantic_readiness_follows_writer_availability() {
    let mut structure = Structure::new();
    structure
        .add_atom(NewAtom::new("").with_mass(Mass::new(12.0)))
        .unwrap();
    let request = ConversionRequest {
        source: SystemFormat::AmberPrmtopInpcrd,
        target: SystemFormat::GromacsTopology,
        structure,
        topology: Topology::new(),
        hamiltonian: Hamiltonian {
            terms: Vec::new(),
            pairwise: None,
            nonbonded: NonbondedRules {
                combination_rule: CombinationRule::LorentzBerthelot,
                charge_scale_12: 0.0,
                charge_scale_13: 0.0,
                charge_scale_14: 1.0 / 1.2,
                lj_scale_12: 0.0,
                lj_scale_13: 0.0,
                lj_scale_14: 0.5,
            },
            settings: nonperiodic_settings(),
        },
        cell: None,
        coordinates: None,
        coordinates_preserved_separately: false,
        policy: ConversionPolicy::default(),
    };
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(plan.status, PlanStatus::Ready);
    assert_eq!(plan.equivalence, Equivalence::Exact);
    assert!(plan.execution_ready);
    assert!(!plan
        .warnings
        .iter()
        .any(|issue| issue.code == "target_writer_unavailable"));
}

#[test]
fn amber_plan_reports_inverse_units_and_approved_losses() {
    let mut request = base_request(SystemFormat::AmberPrmtopInpcrd);
    request.cell =
        Some(mol_core::Cell::orthogonal([2.0; 3], [mol_core::Periodicity::Periodic; 3]).unwrap());
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::Periodic,
        long_range_electrostatics: LongRangeElectrostatics::Unknown,
        cutoff: None,
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    request.policy = ConversionPolicy::default()
        .allow_loss(LossKind::UnknownRunSettings)
        .allow_loss(LossKind::BondOrders);
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(
        plan.status,
        PlanStatus::ReadyWithApprovedLosses,
        "{plan:#?}"
    );
    assert_eq!(plan.equivalence, Equivalence::Approximate);
    assert!(plan.execution_ready);
    assert!(plan.losses.iter().all(|loss| loss.approved));
    for field in [
        "atomic charge",
        "length",
        "energy",
        "bond force constant",
        "box angle",
    ] {
        assert!(plan.unit_changes.iter().any(|change| change.field == field));
    }
}

#[test]
fn openmm_metadata_and_bond_order_losses_require_approval() {
    let mut request = base_request(SystemFormat::OpenMmSystemXml);
    request.hamiltonian.settings = nonperiodic_settings();
    let blocked = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(blocked.status, PlanStatus::Blocked);
    assert!(blocked
        .losses
        .iter()
        .any(|loss| loss.kind == LossKind::StructuralMetadata));
    assert!(blocked
        .losses
        .iter()
        .any(|loss| loss.kind == LossKind::BondOrders));
    // The fixture's mixed type pair does not follow Lorentz-Berthelot.
    assert!(blocked.losses.iter().any(|loss| {
        loss.kind == LossKind::NonbondedCombinationRule
            && loss.field == "hamiltonian.pairwise.lj"
            && loss.affected == 1
    }));

    request.policy = ConversionPolicy::default()
        .allow_loss(LossKind::StructuralMetadata)
        .allow_loss(LossKind::BondOrders)
        .allow_loss(LossKind::NonbondedCombinationRule);
    let approved = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(approved.status, PlanStatus::ReadyWithApprovedLosses);
    assert!(approved.execution_ready);
    assert!(approved.losses.iter().all(|loss| loss.approved));
}

#[test]
fn gromacs_coordinate_metadata_loss_is_explicit() {
    let mut request = base_request(SystemFormat::GromacsTopology);
    request.hamiltonian.settings = nonperiodic_settings();
    let mut frame = Frame::with_particle_count(4).unwrap();
    frame.set_step(Some(7));
    frame.set_forces(Some(vec![0.0; 12])).unwrap();
    request.coordinates = Some(frame);
    let blocked = ConversionPlanner::plan(&request).unwrap();
    assert!(blocked
        .losses
        .iter()
        .any(|loss| { loss.kind == LossKind::CoordinateMetadata && loss.affected == 2 }));
    request.policy = ConversionPolicy::default()
        .allow_loss(LossKind::BondOrders)
        .allow_loss(LossKind::CoordinateMetadata);
    let approved = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(approved.status, PlanStatus::ReadyWithApprovedLosses);
    assert!(approved.losses.iter().all(|loss| loss.approved));
}

#[test]
fn unknown_settings_block_exact_equivalence_unless_approved() {
    let mut request = base_request(SystemFormat::GromacsTopology);
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::Unknown,
        long_range_electrostatics: LongRangeElectrostatics::Unknown,
        cutoff: None,
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    request.policy = ConversionPolicy::default().allow_loss(LossKind::BondOrders);
    let blocked = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(blocked.status, PlanStatus::Blocked);
    assert!(blocked
        .blockers
        .iter()
        .any(|issue| issue.code == "loss_not_approved"));
    request.policy = request.policy.allow_loss(LossKind::UnknownRunSettings);
    let approved = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(approved.status, PlanStatus::ReadyWithApprovedLosses);
    assert_eq!(approved.equivalence, Equivalence::Approximate);
}

#[test]
fn combination_rule_mismatch_has_an_explicit_alternative() {
    let mut request = base_request(SystemFormat::OpenMmSystemXml);
    request.hamiltonian.settings = nonperiodic_settings();
    request.hamiltonian.nonbonded.combination_rule = CombinationRule::Geometric;
    let plan = ConversionPlanner::plan(&request).unwrap();
    let loss = plan
        .losses
        .iter()
        .find(|loss| loss.kind == LossKind::NonbondedCombinationRule)
        .unwrap();
    assert!(!loss.approved);
    assert!(loss.alternative.as_deref().unwrap().contains("O(N^2)"));
}

#[test]
fn amber_reports_metadata_constraints_and_run_setting_losses() {
    let mut request = base_request(SystemFormat::AmberPrmtopInpcrd);
    request.hamiltonian.settings = nonperiodic_settings();
    request.structure.atoms[0].name = "LONGNAME".to_owned();
    request.structure.atoms[0].formal_charge = Some(1.0);
    request
        .topology
        .add_constraint(AtomId::from_raw(0), AtomId::from_raw(1), Length::new(0.15))
        .unwrap();
    request.hamiltonian.settings.cutoff = Some(Length::new(1.0));
    let plan = ConversionPlanner::plan(&request).unwrap();
    for kind in [
        LossKind::StructuralMetadata,
        LossKind::FormalCharges,
        LossKind::Constraints,
        LossKind::RunSettings,
    ] {
        assert!(
            plan.losses.iter().any(|loss| loss.kind == kind),
            "missing {kind:?}"
        );
    }
    assert_eq!(plan.status, PlanStatus::Blocked);
}

#[test]
fn invalid_ir_and_coordinate_count_mismatches_return_errors() {
    let mut request = base_request(SystemFormat::GromacsTopology);
    request.coordinates = Some(Frame::with_particle_count(3).unwrap());
    assert!(ConversionPlanner::plan(&request).is_err());

    let mut request = base_request(SystemFormat::GromacsTopology);
    request.structure.atoms[1].source_number = request.structure.atoms[0].source_number;
    assert!(ConversionPlanner::plan(&request).is_err());
}

#[test]
fn periodic_cell_and_cutoff_blockers_have_stable_codes() {
    let mut request = base_request(SystemFormat::GromacsTopology);
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::Periodic,
        long_range_electrostatics: LongRangeElectrostatics::None,
        cutoff: None,
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan
        .blockers
        .iter()
        .any(|issue| issue.code == "missing_periodic_cell"));

    let mut request = base_request(SystemFormat::GromacsTopology);
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::NonPeriodic,
        long_range_electrostatics: LongRangeElectrostatics::Cutoff,
        cutoff: None,
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan
        .blockers
        .iter()
        .any(|issue| issue.code == "missing_cutoff"));
}

#[test]
fn summary_and_mappings_are_deterministic() {
    let mut request = base_request(SystemFormat::GromacsTopology);
    request.hamiltonian.settings = nonperiodic_settings();
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert_eq!(plan.summary.atoms, 4);
    assert_eq!(plan.summary.bonds, 3);
    assert_eq!(plan.summary.angles, 2);
    assert_eq!(plan.summary.dihedrals, 1);
    assert_eq!(plan.summary.exclusions, 5);
    assert_eq!(plan.summary.exceptions, 1);
    assert_eq!(plan.mappings.len(), 13);
    assert!(plan.mappings.iter().any(|mapping| {
        mapping.source_field == "atoms" && mapping.target_field == "[ atoms ]" && mapping.count == 4
    }));
}

#[test]
fn openmm_unrepresentable_switching_and_cutoff_are_reported() {
    let mut request = base_request(SystemFormat::OpenMmSystemXml);
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::NonPeriodic,
        long_range_electrostatics: LongRangeElectrostatics::Cutoff,
        cutoff: Some(Length::new(1.0)),
        force_switch: ForceSwitch::Switch,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: Some(Length::new(0.5)),
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(
        plan.losses
            .iter()
            .filter(|loss| loss.kind == LossKind::RunSettings)
            .count()
            >= 2
    );
}

#[test]
fn openmm_potential_shifting_is_reported_as_run_settings_loss() {
    let mut request = base_request(SystemFormat::OpenMmSystemXml);
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::NonPeriodic,
        long_range_electrostatics: LongRangeElectrostatics::Cutoff,
        cutoff: Some(Length::new(1.0)),
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::Shift,
        coulomb_potential_switch: PotentialSwitch::Shift,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan.losses.iter().any(|loss| {
        loss.kind == LossKind::RunSettings && loss.field == "settings.switch_function"
    }));
}

#[test]
fn amber_exceptions_may_be_a_subset_of_proper_dihedral_pairs() {
    let mut request = base_request(SystemFormat::AmberPrmtopInpcrd);
    request.topology.exceptions.clear();
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(!plan
        .losses
        .iter()
        .any(|loss| loss.field == "AMBER topology classification"));
}

#[test]
fn amber_topology_classification_and_mass_are_validated() {
    let mut request = base_request(SystemFormat::AmberPrmtopInpcrd);
    request.hamiltonian.settings = nonperiodic_settings();
    request.topology.exclusions.pop();
    request.structure.atoms[0].mass = None;
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan
        .losses
        .iter()
        .any(|loss| loss.kind == LossKind::TopologyClassification));
    assert!(plan
        .blockers
        .iter()
        .any(|issue| issue.code == "invalid_atom_mass"));
}

#[test]
fn plan_serializes_with_stable_snake_case_tags() {
    let mut request = base_request(SystemFormat::GromacsTopology);
    request.hamiltonian.settings = nonperiodic_settings();
    let plan = ConversionPlanner::plan(&request).unwrap();
    let json = serde_json::to_string(&plan).unwrap();
    assert!(json.contains("\"status\":\"blocked\""));
    assert!(json.contains("\"target\":\"gromacs_topology\""));
    assert!(json.contains("\"kind\":\"bond_orders\""));
    let decoded: mol_convert::ConversionPlan = serde_json::from_str(&json).unwrap();
    assert_eq!(decoded, plan);
}
