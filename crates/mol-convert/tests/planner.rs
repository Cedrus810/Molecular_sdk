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
    NonbondedRules, PmeSettings, PotentialSwitch, PotentialTerm, SimulationSettings, Topology,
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
        pme: None,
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
            cmap_grids: Vec::new(),
            torsion_tables: Vec::new(),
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
        pme: None,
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
    // The writer stores such pairs in a CustomNonbondedForce, so nothing is lost.
    assert!(blocked
        .losses
        .iter()
        .all(|loss| loss.kind != LossKind::NonbondedCombinationRule));
    assert!(blocked
        .warnings
        .iter()
        .any(|warning| warning.code == "openmm_custom_nonbonded_force"));

    request.policy = ConversionPolicy::default()
        .allow_loss(LossKind::StructuralMetadata)
        .allow_loss(LossKind::BondOrders);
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
        pme: None,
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
fn geometric_mixing_is_no_loss_because_type_pairs_are_written() {
    for target in [
        SystemFormat::OpenMmSystemXml,
        SystemFormat::AmberPrmtopInpcrd,
    ] {
        let mut request = base_request(target);
        request.hamiltonian.settings = nonperiodic_settings();
        request.hamiltonian.nonbonded.combination_rule = CombinationRule::Geometric;
        let plan = ConversionPlanner::plan(&request).unwrap();
        assert!(plan
            .losses
            .iter()
            .all(|loss| loss.kind != LossKind::NonbondedCombinationRule));
        assert!(plan
            .warnings
            .iter()
            .any(|issue| issue.code == "combination_rule_as_type_pairs"));
    }
}

#[test]
fn amber_loses_position_restraints_and_reports_the_torsion_energy_shift() {
    let mut request = base_request(SystemFormat::AmberPrmtopInpcrd);
    request.hamiltonian.settings = nonperiodic_settings();
    let atom = AtomId::from_raw(0);
    request
        .hamiltonian
        .terms
        .push(PotentialTerm::PositionRestraint {
            atoms: [atom],
            force_constants_kj_per_mol_nm2: [1000.0; 3],
            reference_nm: [0.0; 3],
            source: "test".to_owned(),
        });
    request
        .hamiltonian
        .terms
        .push(PotentialTerm::FlatBottomRestraint {
            atoms: [atom],
            axes: [true, true, false],
            radius_nm: 0.1,
            inverted: false,
            force_constant_kj_per_mol_nm2: 1000.0,
            reference_nm: [0.0; 3],
            source: "test".to_owned(),
        });
    // A constant that no choice of signs can produce.
    request
        .hamiltonian
        .terms
        .push(PotentialTerm::DihedralRyckaertBellemans {
            atoms: [0, 1, 0, 1].map(AtomId::from_raw),
            coefficients_kj_per_mol: [7.0, -2.0, 0.0, 0.0, 0.0, 0.0],
            source: "test".to_owned(),
        });
    let plan = ConversionPlanner::plan(&request).unwrap();
    let loss = plan
        .losses
        .iter()
        .find(|loss| loss.kind == LossKind::PositionRestraints)
        .unwrap();
    assert!(!loss.approved && loss.affected == 2);
    let shift = plan
        .warnings
        .iter()
        .find(|issue| issue.code == "ryckaert_bellemans_as_periodic")
        .unwrap();
    assert!(shift.message.contains("5.000000"), "{}", shift.message);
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
        pme: None,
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
        pme: None,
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
        pme: None,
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
        pme: None,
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
fn openmm_pme_interpolation_order_loss_is_reported() {
    let mut request = base_request(SystemFormat::OpenMmSystemXml);
    request.cell =
        Some(mol_core::Cell::orthogonal([3.0; 3], [mol_core::Periodicity::Periodic; 3]).unwrap());
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::Periodic,
        long_range_electrostatics: LongRangeElectrostatics::Pme,
        cutoff: Some(Length::new(0.9)),
        pme: Some(PmeSettings {
            beta_per_nm: Some(3.0),
            nx: Some(32),
            ny: Some(40),
            nz: Some(48),
            fourier_spacing_nm: None,
            interpolation_order: Some(4),
        }),
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan.losses.iter().any(|loss| {
        loss.kind == LossKind::RunSettings && loss.field == "settings.pme.interpolation_order"
    }));
}

#[test]
fn openmm_pme_fourier_spacing_loss_is_reported() {
    let mut request = base_request(SystemFormat::OpenMmSystemXml);
    request.cell =
        Some(mol_core::Cell::orthogonal([3.0; 3], [mol_core::Periodicity::Periodic; 3]).unwrap());
    request.hamiltonian.settings = SimulationSettings {
        boundary: BoundaryCondition::Periodic,
        long_range_electrostatics: LongRangeElectrostatics::Pme,
        cutoff: Some(Length::new(0.9)),
        pme: Some(PmeSettings {
            fourier_spacing_nm: Some(0.125),
            interpolation_order: Some(5),
            ..PmeSettings::default()
        }),
        force_switch: ForceSwitch::None,
        lj_potential_switch: PotentialSwitch::None,
        coulomb_potential_switch: PotentialSwitch::None,
        switch_distance: None,
        dielectric_constant: None,
        reaction_field_dielectric_constant: None,
    };
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan.losses.iter().any(|loss| {
        loss.kind == LossKind::RunSettings && loss.field == "settings.pme.fourier_spacing_nm"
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

fn water_virtual_site_request(
    target: SystemFormat,
    geometry: mol_model::VirtualSiteGeometry,
    parents: Vec<AtomId>,
    site_mass: f64,
) -> ConversionRequest {
    let mut structure = Structure::new();
    let chain = structure.add_chain("SYSTEM", None).unwrap();
    let residue = structure.add_residue("WAT", Some(1), Some(chain)).unwrap();
    let o = structure
        .add_atom(
            NewAtom::new("O")
                .with_element("O")
                .with_source_number(1)
                .with_residue(residue, Some(chain))
                .with_mass(Mass::new(15.9994)),
        )
        .unwrap();
    let h1 = structure
        .add_atom(
            NewAtom::new("H1")
                .with_element("H")
                .with_source_number(2)
                .with_residue(residue, Some(chain))
                .with_mass(Mass::new(1.008)),
        )
        .unwrap();
    let h2 = structure
        .add_atom(
            NewAtom::new("H2")
                .with_element("H")
                .with_source_number(3)
                .with_residue(residue, Some(chain))
                .with_mass(Mass::new(1.008)),
        )
        .unwrap();
    let ep = structure
        .add_atom(
            NewAtom::new("EPW")
                .with_source_number(4)
                .with_residue(residue, Some(chain))
                .with_mass(Mass::new(site_mass)),
        )
        .unwrap();
    let mut topology = Topology::new();
    topology.add_bond(o, h1).unwrap();
    topology.add_bond(o, h2).unwrap();
    topology.add_bond(h1, h2).unwrap();
    structure
        .add_bond(o, h1, mol_core::BondOrder::Single)
        .unwrap();
    structure
        .add_bond(o, h2, mol_core::BondOrder::Single)
        .unwrap();
    structure
        .add_bond(h1, h2, mol_core::BondOrder::Single)
        .unwrap();
    topology.add_exclusion(o, h1).unwrap();
    topology.add_exclusion(o, h2).unwrap();
    topology.add_exclusion(h1, h2).unwrap();
    topology.add_exclusion(o, ep).unwrap();
    topology.add_exclusion(h1, ep).unwrap();
    topology.add_exclusion(h2, ep).unwrap();
    topology
        .add_virtual_site_with_geometry(ep, parents, geometry)
        .unwrap();
    ConversionRequest {
        source: SystemFormat::AmberPrmtopInpcrd,
        target,
        structure,
        topology,
        hamiltonian: Hamiltonian {
            terms: vec![
                mol_model::PotentialTerm::BondHarmonic {
                    atoms: [o, h1],
                    force_constant_kj_per_mol_nm2: 462_750.4,
                    equilibrium: Length::new(0.09572),
                    source: "test".to_owned(),
                },
                mol_model::PotentialTerm::BondHarmonic {
                    atoms: [o, h2],
                    force_constant_kj_per_mol_nm2: 462_750.4,
                    equilibrium: Length::new(0.09572),
                    source: "test".to_owned(),
                },
                mol_model::PotentialTerm::BondHarmonic {
                    atoms: [h1, h2],
                    force_constant_kj_per_mol_nm2: 462_750.4,
                    equilibrium: Length::new(0.15139),
                    source: "test".to_owned(),
                },
            ],
            cmap_grids: Vec::new(),
            torsion_tables: Vec::new(),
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
    }
}

#[test]
fn planner_allows_supported_virtual_sites_with_zero_mass() {
    let parents3 = vec![
        AtomId::from_raw(0),
        AtomId::from_raw(1),
        AtomId::from_raw(2),
    ];
    let parents2 = vec![AtomId::from_raw(0), AtomId::from_raw(1)];
    let tip4p = mol_model::VirtualSiteGeometry::Linear {
        weights: vec![0.786_646_558, 0.106_676_721, 0.106_676_721],
    };
    let linear2 = mol_model::VirtualSiteGeometry::Linear {
        weights: vec![0.7, 0.3],
    };
    let tip5p = mol_model::VirtualSiteGeometry::OutOfPlane {
        weights: [1.689_816_52, -0.344_908_26, -0.344_908_26],
        cross_coefficient: 6.443_790_3,
    };

    for target in [
        SystemFormat::GromacsTopology,
        SystemFormat::OpenMmSystemXml,
        SystemFormat::AmberPrmtopInpcrd,
    ] {
        let request = water_virtual_site_request(target, tip4p.clone(), parents3.clone(), 0.0);
        let plan = ConversionPlanner::plan(&request).unwrap();
        assert!(
            !plan
                .losses
                .iter()
                .any(|loss| loss.kind == LossKind::VirtualSites),
            "{target:?} should allow symmetric 3-parent linear water virtual sites: {plan:#?}"
        );
        assert!(
            !plan
                .blockers
                .iter()
                .any(|issue| issue.code == "invalid_atom_mass"),
            "{target:?} should allow zero mass for virtual sites"
        );
    }

    for target in [SystemFormat::GromacsTopology, SystemFormat::OpenMmSystemXml] {
        for (geometry, parents) in [
            (linear2.clone(), parents2.clone()),
            (tip5p.clone(), parents3.clone()),
        ] {
            let request = water_virtual_site_request(target, geometry, parents, 0.0);
            let plan = ConversionPlanner::plan(&request).unwrap();
            assert!(
                !plan
                    .losses
                    .iter()
                    .any(|loss| loss.kind == LossKind::VirtualSites),
                "{target:?} should support 2-parent linear and out-of-plane virtual sites: {plan:#?}"
            );
        }
    }
}

#[test]
fn planner_rejects_unrepresentable_virtual_sites_and_bad_masses() {
    let parents3 = vec![
        AtomId::from_raw(0),
        AtomId::from_raw(1),
        AtomId::from_raw(2),
    ];
    let parents2 = vec![AtomId::from_raw(0), AtomId::from_raw(1)];

    // AMBER rejects 2-parent linear, asymmetric 3-parent linear, and out-of-plane.
    for (geometry, parents) in [
        (
            mol_model::VirtualSiteGeometry::Linear {
                weights: vec![0.7, 0.3],
            },
            parents2.clone(),
        ),
        (
            mol_model::VirtualSiteGeometry::Linear {
                weights: vec![0.6, 0.25, 0.15],
            },
            parents3.clone(),
        ),
        (
            mol_model::VirtualSiteGeometry::OutOfPlane {
                weights: [1.689_816_52, -0.344_908_26, -0.344_908_26],
                cross_coefficient: 6.443_790_3,
            },
            parents3.clone(),
        ),
    ] {
        let request =
            water_virtual_site_request(SystemFormat::AmberPrmtopInpcrd, geometry, parents, 0.0);
        let plan = ConversionPlanner::plan(&request).unwrap();
        assert!(
            plan.losses
                .iter()
                .any(|loss| loss.kind == LossKind::VirtualSites),
            "AMBER should report VirtualSites loss for unsupported geometry"
        );
        assert_eq!(plan.status, PlanStatus::Blocked);
    }

    // GROMACS rejects linear weights that do not sum to 1.
    let bad_sum = mol_model::VirtualSiteGeometry::Linear {
        weights: vec![0.5, 0.3],
    };
    let request = water_virtual_site_request(SystemFormat::GromacsTopology, bad_sum, parents2, 0.0);
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan
        .losses
        .iter()
        .any(|loss| loss.kind == LossKind::VirtualSites));
    assert_eq!(plan.status, PlanStatus::Blocked);

    // OpenMM rejects out-of-plane weights that do not sum to 1.
    let bad_oop = mol_model::VirtualSiteGeometry::OutOfPlane {
        weights: [0.5, 0.2, 0.2],
        cross_coefficient: 1.0,
    };
    let request = water_virtual_site_request(
        SystemFormat::OpenMmSystemXml,
        bad_oop,
        parents3.clone(),
        0.0,
    );
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan
        .losses
        .iter()
        .any(|loss| loss.kind == LossKind::VirtualSites));
    assert_eq!(plan.status, PlanStatus::Blocked);

    // Ordinary atom with zero mass is rejected by IR validation, and missing mass is blocked.
    let mut request = water_virtual_site_request(
        SystemFormat::GromacsTopology,
        mol_model::VirtualSiteGeometry::Linear {
            weights: vec![0.8, 0.1, 0.1],
        },
        parents3,
        0.0,
    );
    request.structure.atoms[0].mass = Some(Mass::new(0.0));
    assert!(ConversionPlanner::plan(&request).is_err());
    request.structure.atoms[0].mass = None;
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan
        .blockers
        .iter()
        .any(|issue| issue.code == "invalid_atom_mass"));
}

#[test]
fn cell_comparison_uses_file_precision_and_warns_before_using_topology_cell() {
    let mut request = base_request(SystemFormat::GromacsTopology);
    request.hamiltonian.settings = nonperiodic_settings();
    request.cell = Some(
        mol_core::Cell::orthogonal([6.0610867; 3], [mol_core::Periodicity::Periodic; 3]).unwrap(),
    );
    let mut frame = Frame::with_particle_count(4).unwrap();
    frame
        .set_cell(Some(
            mol_core::Cell::orthogonal([6.06109; 3], [mol_core::Periodicity::Periodic; 3]).unwrap(),
        ))
        .unwrap();
    request.coordinates = Some(frame.clone());
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan
        .warnings
        .iter()
        .any(|issue| issue.code == "cell_precision_matched"));

    frame
        .set_cell(Some(
            mol_core::Cell::orthogonal([6.0710867; 3], [mol_core::Periodicity::Periodic; 3])
                .unwrap(),
        ))
        .unwrap();
    request.coordinates = Some(frame);
    assert!(ConversionPlanner::plan(&request).is_err());
}

#[test]
fn amber_omits_unrepresentable_chain_labels_as_metadata_loss() {
    let mut request = base_request(SystemFormat::AmberPrmtopInpcrd);
    request.hamiltonian.settings = nonperiodic_settings();
    request.structure.chains[0].name = "LONG_CHAIN_NAME".to_owned();
    request.structure.chains[0].source_id = Some("amber-0-LONG_CHAIN_NAME".to_owned());
    request.policy = ConversionPolicy::default()
        .allow_loss(LossKind::StructuralMetadata)
        .allow_loss(LossKind::BondOrders)
        .allow_loss(LossKind::RunSettings);
    let plan = ConversionPlanner::plan(&request).unwrap();
    assert!(plan.losses.iter().any(|loss| {
        loss.kind == LossKind::StructuralMetadata
            && loss.field == "RESIDUE_CHAINID"
            && loss
                .detail
                .contains("entire optional field will be omitted")
    }));
    assert!(plan.execution_ready, "{plan:#?}");
}

#[test]
fn planner_accepts_sites_at_fixed_distances_where_engines_have_them() {
    let parents = vec![
        AtomId::from_raw(0),
        AtomId::from_raw(1),
        AtomId::from_raw(2),
    ];
    let site = |position_nm: [f64; 3]| mol_model::VirtualSiteGeometry::LocalFrame {
        origin: vec![1.0, 0.0, 0.0],
        x: vec![-1.0, 0.5, 0.5],
        y: vec![-1.0, 1.0, 0.0],
        position_nm,
    };
    let in_plane = site([-0.03, 0.0, 0.0]);
    let above = site([-0.03, 0.0, 0.04]);
    for (target, geometry, accepted) in [
        (SystemFormat::OpenMmSystemXml, &in_plane, true),
        (SystemFormat::OpenMmSystemXml, &above, true),
        (SystemFormat::GromacsTopology, &in_plane, true),
        (SystemFormat::GromacsTopology, &above, false),
        (SystemFormat::AmberPrmtopInpcrd, &in_plane, false),
    ] {
        let request = water_virtual_site_request(target, geometry.clone(), parents.clone(), 0.0);
        let plan = ConversionPlanner::plan(&request).unwrap();
        let lost = plan
            .losses
            .iter()
            .any(|loss| loss.kind == LossKind::VirtualSites);
        assert_eq!(lost, !accepted, "{target:?} {geometry:?}");
    }
}

#[test]
fn tabulated_dihedrals_block_amber_only() {
    for (target, blocked) in [
        (SystemFormat::AmberPrmtopInpcrd, true),
        (SystemFormat::GromacsTopology, false),
        (SystemFormat::OpenMmSystemXml, false),
    ] {
        let mut request = base_request(target);
        request.hamiltonian.torsion_tables =
            vec![mol_model::TorsionTable::new(vec![0.0, 1.0, 0.0], vec![0.1; 3]).unwrap()];
        request
            .hamiltonian
            .terms
            .push(PotentialTerm::DihedralTabulated {
                atoms: [0, 1, 0, 1].map(AtomId::from_raw),
                table: 0,
                scale: 1.0,
                source: "test".to_owned(),
            });
        let plan = ConversionPlanner::plan(&request).unwrap();
        assert_eq!(plan.summary.tabulated_dihedral_terms, 1);
        let found = plan
            .blockers
            .iter()
            .any(|issue| issue.code == "unsupported_tabulated_dihedral");
        assert_eq!(found, blocked, "{target:?}");
    }
}
