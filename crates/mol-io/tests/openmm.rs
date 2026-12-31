#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::fs;
use std::path::{Path, PathBuf};

use mol_core::{AtomId, Cell, Length, MolError, Periodicity};
use mol_io::{
    AmberReadOptions, AmberSystemReader, OpenMMReadOptions, OpenMMSystemReader, OpenMMSystemWriter,
};
use mol_model::{
    BoundaryCondition, ForceSwitch, LongRangeElectrostatics, PairwiseNonbonded, PmeSettings,
    PotentialSwitch, PotentialTerm, TorsionTable, VirtualSite, VirtualSiteId,
};

fn fixture_path() -> PathBuf {
    openmm_fixture("system.xml")
}

fn openmm_fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/openmm")
        .join(name)
}

fn read_positions(path: &Path, expected: usize) -> Vec<f64> {
    let text = fs::read_to_string(path).unwrap();
    let mut tokens = text.split_whitespace();
    assert_eq!(tokens.next().unwrap().parse::<usize>().unwrap(), expected);
    tokens
        .map(|value| value.parse::<f64>().unwrap())
        .collect::<Vec<_>>()
}

fn read_fixture() -> mol_io::OpenMMSystem {
    OpenMMSystemReader::read_path(fixture_path(), OpenMMReadOptions::default()).unwrap()
}

#[test]
fn writer_round_trips_system_xml_and_reference_values() {
    let system = read_fixture();
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("written.xml");
    OpenMMSystemWriter::write_path(&output, &system).unwrap();
    let text = fs::read_to_string(&output).unwrap();
    for required in [
        "<PeriodicBoxVectors>",
        "<Constraints>",
        "type=\"HarmonicBondForce\"",
        "type=\"HarmonicAngleForce\"",
        "type=\"PeriodicTorsionForce\"",
        "type=\"NonbondedForce\"",
        "<GlobalParameters/>",
        "<ParticleOffsets/>",
        "<ExceptionOffsets/>",
    ] {
        assert!(text.contains(required), "missing {required}");
    }

    let reread = OpenMMSystemReader::read_path(&output, OpenMMReadOptions::default()).unwrap();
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
    assert_eq!(reread.cell, system.cell);
    assert_eq!(reread.hamiltonian.settings, system.hamiltonian.settings);
    assert_eq!(reread.force_types, system.force_types);

    let positions = [
        0.0, 0.0, 0.0, 0.10, 0.0, 0.0, 0.20, 0.10, 0.0, 0.25, 0.15, 0.08, 0.60, 0.50, 0.40,
    ];
    let before = system.hamiltonian.evaluate_reference(&positions).unwrap();
    let after = reread.hamiltonian.evaluate_reference(&positions).unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-10);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-10);
    }
}

#[test]
fn writer_round_trips_solvated_system() {
    let system = OpenMMSystemReader::read_path(
        openmm_fixture("solvated-system.xml"),
        OpenMMReadOptions::default(),
    )
    .unwrap();
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("solvated-written.xml");
    OpenMMSystemWriter::write_path(&output, &system).unwrap();
    let reread = OpenMMSystemReader::read_path(&output, OpenMMReadOptions::default()).unwrap();
    assert_eq!(reread.structure.atoms.len(), system.structure.atoms.len());
    assert_eq!(reread.cell, system.cell);
    assert_eq!(reread.hamiltonian.settings, system.hamiltonian.settings);
    let positions = read_positions(
        &openmm_fixture("solvated-coordinates.txt"),
        system.structure.atoms.len(),
    );
    let before = system
        .hamiltonian
        .evaluate_reference_in_cell(&positions, system.cell.as_ref().unwrap())
        .unwrap();
    let after = reread
        .hamiltonian
        .evaluate_reference_in_cell(&positions, reread.cell.as_ref().unwrap())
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

#[test]
fn pme_parameters_round_trip_in_explicit_and_automatic_modes() {
    let mut system = read_fixture();
    system.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
    system.hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    system.hamiltonian.settings.cutoff = Some(Length::new(1.0));
    system.hamiltonian.settings.dielectric_constant = None;
    system
        .hamiltonian
        .settings
        .reaction_field_dielectric_constant = None;
    system.hamiltonian.settings.pme = Some(PmeSettings {
        beta_per_nm: Some(3.0),
        nx: Some(32),
        ny: Some(40),
        nz: Some(48),
        fourier_spacing_nm: None,
        interpolation_order: Some(5),
    });
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("pme.xml");
    OpenMMSystemWriter::write_path(&output, &system).unwrap();
    let text = fs::read_to_string(&output).unwrap();
    assert!(text.contains("alpha=\"3\""));
    assert!(text.contains("nx=\"32\""));
    assert!(text.contains("ny=\"40\""));
    assert!(text.contains("nz=\"48\""));
    let reread = OpenMMSystemReader::read_path(&output, OpenMMReadOptions::default()).unwrap();
    assert_eq!(
        reread.hamiltonian.settings.pme,
        system.hamiltonian.settings.pme
    );

    system.hamiltonian.settings.pme = Some(PmeSettings {
        beta_per_nm: Some(3.0),
        nx: None,
        ny: None,
        nz: None,
        fourier_spacing_nm: None,
        interpolation_order: Some(5),
    });
    OpenMMSystemWriter::write_path(&output, &system).unwrap();
    let text = fs::read_to_string(&output).unwrap();
    assert!(text.contains("alpha=\"0\""));
    assert!(text.contains("nx=\"0\""));
    let reread = OpenMMSystemReader::read_path(&output, OpenMMReadOptions::default()).unwrap();
    let pme = reread.hamiltonian.settings.pme.unwrap();
    assert!((pme.beta_per_nm.unwrap() - 3.0).abs() < 1.0e-12);
    assert_eq!((pme.nx, pme.ny, pme.nz), (None, None, None));
}

#[test]
fn pme_writer_rejects_nondefault_interpolation_and_partial_grids() {
    let mut system = read_fixture();
    system.hamiltonian.settings.boundary = BoundaryCondition::Periodic;
    system.hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    system.hamiltonian.settings.cutoff = Some(Length::new(1.0));
    system.hamiltonian.settings.dielectric_constant = None;
    system
        .hamiltonian
        .settings
        .reaction_field_dielectric_constant = None;
    for pme in [
        PmeSettings {
            beta_per_nm: Some(3.0),
            nx: Some(32),
            ny: Some(40),
            nz: Some(48),
            fourier_spacing_nm: None,
            interpolation_order: Some(4),
        },
        PmeSettings {
            beta_per_nm: Some(3.0),
            nx: Some(32),
            ny: None,
            nz: Some(48),
            fourier_spacing_nm: None,
            interpolation_order: Some(5),
        },
        PmeSettings {
            beta_per_nm: Some(3.0),
            fourier_spacing_nm: Some(0.125),
            interpolation_order: Some(5),
            ..PmeSettings::default()
        },
    ] {
        system.hamiltonian.settings.pme = Some(pme);
        let temp = tempfile::tempdir().unwrap();
        let output = temp.path().join("rejected.xml");
        assert!(OpenMMSystemWriter::write_path(&output, &system).is_err());
        assert!(!output.exists());
    }
}

#[test]
fn writer_accepts_constrained_bonds_without_harmonic_terms() {
    let mut system = read_fixture();
    let bond = system.topology.bonds[0].clone();
    let equilibrium = system
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::BondHarmonic {
                atoms, equilibrium, ..
            } if *atoms == bond.atoms => Some(*equilibrium),
            _ => None,
        })
        .unwrap();
    system
        .topology
        .add_constraint(bond.atoms[0], bond.atoms[1], equilibrium)
        .unwrap();
    system.hamiltonian.terms.retain(|term| {
        !matches!(
            term,
            PotentialTerm::BondHarmonic { atoms, .. } if *atoms == bond.atoms
        )
    });

    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("constrained.xml");
    OpenMMSystemWriter::write_path(&output, &system).unwrap();
    let reread = OpenMMSystemReader::read_path(&output, OpenMMReadOptions::default()).unwrap();
    assert_eq!(
        reread.topology.constraints.len(),
        system.topology.constraints.len()
    );
    assert!(!reread.hamiltonian.terms.iter().any(|term| {
        matches!(
            term,
            PotentialTerm::BondHarmonic { atoms, .. } if *atoms == bond.atoms
        )
    }));
}

#[test]
fn writer_serializes_amber_alanine_as_openmm_system() {
    let amber = AmberSystemReader::read_paths(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/amber/ala-dipeptide.prmtop"),
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/amber/ala-dipeptide.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    let mut system = mol_io::OpenMMSystem {
        structure: amber.topology.structure,
        topology: amber.topology.topology,
        hamiltonian: amber.topology.hamiltonian,
        cell: amber.topology.cell,
        warnings: Vec::new(),
        force_types: Vec::new(),
    };
    system.hamiltonian.settings.boundary = BoundaryCondition::NonPeriodic;
    system.hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::None;
    system.hamiltonian.settings.cutoff = None;
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("alanine.xml");
    OpenMMSystemWriter::write_path(&output, &system).unwrap();
    let reread = OpenMMSystemReader::read_path(&output, OpenMMReadOptions::default()).unwrap();
    let positions = amber.coordinates.frame.positions();
    let before = system.hamiltonian.evaluate_reference(positions).unwrap();
    let after = reread.hamiltonian.evaluate_reference(positions).unwrap();
    assert!(
        (before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-6,
        "source {} vs written {}",
        before.energy_kj_per_mol,
        after.energy_kj_per_mol
    );
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-6);
    }
}

#[test]
fn writer_rejects_unrepresentable_systems() {
    let base = read_fixture();
    let mutations = [
        |system: &mut mol_io::OpenMMSystem| {
            system.hamiltonian.settings.force_switch = ForceSwitch::Switch;
            system.hamiltonian.settings.switch_distance = Some(Length::new(0.5));
        },
        |system: &mut mol_io::OpenMMSystem| {
            system.hamiltonian.settings.lj_potential_switch = PotentialSwitch::Shift;
            system.hamiltonian.settings.coulomb_potential_switch = PotentialSwitch::Shift;
            system.hamiltonian.settings.switch_distance = None;
        },
        |system: &mut mol_io::OpenMMSystem| {
            system.hamiltonian.settings.lj_potential_switch = PotentialSwitch::Switch;
            system.hamiltonian.settings.coulomb_potential_switch = PotentialSwitch::Switch;
            system.hamiltonian.settings.switch_distance = Some(Length::new(0.5));
        },
        |system: &mut mol_io::OpenMMSystem| {
            system.hamiltonian.settings.boundary = BoundaryCondition::NonPeriodic;
            system.hamiltonian.settings.long_range_electrostatics = LongRangeElectrostatics::Cutoff;
            system.hamiltonian.settings.force_switch = ForceSwitch::None;
            system.hamiltonian.settings.lj_potential_switch = PotentialSwitch::None;
            system.hamiltonian.settings.coulomb_potential_switch = PotentialSwitch::None;
            system.hamiltonian.settings.switch_distance = None;
            system.hamiltonian.settings.dielectric_constant = None;
            system
                .hamiltonian
                .settings
                .reaction_field_dielectric_constant = None;
        },
        |system: &mut mol_io::OpenMMSystem| {
            let pairwise = system.hamiltonian.pairwise.as_mut().unwrap();
            let index = PairwiseNonbonded::table_index(0, 1);
            pairwise.lj[index].epsilon_kj_per_mol += 0.1;
        },
        |system: &mut mol_io::OpenMMSystem| {
            // Non-zero mass virtual site must be rejected.
            system.topology.virtual_sites.push(VirtualSite {
                id: VirtualSiteId::from_raw(0),
                atom: AtomId::from_raw(0),
                parents: vec![AtomId::from_raw(1), AtomId::from_raw(2)],
                geometry: mol_model::VirtualSiteGeometry::Linear {
                    weights: vec![0.5, 0.5],
                },
            });
        },
        |system: &mut mol_io::OpenMMSystem| {
            // Four-parent linear virtual site is outside the OpenMM subset.
            system.structure.atoms[0].mass = Some(mol_core::Mass::new(0.0));
            system.topology.virtual_sites.push(VirtualSite {
                id: VirtualSiteId::from_raw(0),
                atom: AtomId::from_raw(0),
                parents: vec![
                    AtomId::from_raw(1),
                    AtomId::from_raw(2),
                    AtomId::from_raw(3),
                    AtomId::from_raw(4),
                ],
                geometry: mol_model::VirtualSiteGeometry::Linear {
                    weights: vec![0.25, 0.25, 0.25, 0.25],
                },
            });
        },
    ];
    for (index, mutate) in mutations.into_iter().enumerate() {
        let mut system = base.clone();
        mutate(&mut system);
        let temp = tempfile::tempdir().unwrap();
        let output = temp.path().join("rejected.xml");
        assert!(
            OpenMMSystemWriter::write_path(&output, &system).is_err(),
            "mutation {index} should be rejected"
        );
        assert!(!output.exists());
    }
}

fn count_terms(system: &mol_io::OpenMMSystem, predicate: impl Fn(&PotentialTerm) -> bool) -> usize {
    system
        .hamiltonian
        .terms
        .iter()
        .filter(|term| predicate(term))
        .count()
}

#[test]
fn reads_system_forces_constraints_and_explicit_nonbonded_terms() {
    let system = read_fixture();
    assert_eq!(system.structure.atoms.len(), 5);
    assert_eq!(system.structure.bonds.len(), 3);
    assert_eq!(system.structure.atoms[0].name, "Particle1");
    assert_eq!(system.structure.atoms[0].source_number, Some(1));
    assert_eq!(system.topology.bonds.len(), 3);
    assert_eq!(system.topology.angles.len(), 2);
    assert_eq!(system.topology.dihedrals.len(), 1);
    assert_eq!(system.topology.constraints.len(), 1);
    assert_eq!(system.topology.exclusions.len(), 5);
    assert_eq!(system.topology.exceptions.len(), 1);
    assert_eq!(system.force_types.len(), 5);
    assert!(system
        .warnings
        .iter()
        .any(|warning| warning.contains("CMMotionRemover")));

    assert_eq!(
        count_terms(&system, |term| matches!(
            term,
            PotentialTerm::BondHarmonic { .. }
        )),
        3
    );
    assert_eq!(
        count_terms(&system, |term| matches!(
            term,
            PotentialTerm::AngleHarmonic { .. }
        )),
        2
    );
    assert_eq!(
        count_terms(&system, |term| matches!(
            term,
            PotentialTerm::DihedralPeriodic { .. }
        )),
        2
    );
    assert_eq!(
        count_terms(&system, |term| matches!(
            term,
            PotentialTerm::NonbondedLj126 { .. }
        )),
        1
    );
    assert_eq!(
        count_terms(&system, |term| matches!(
            term,
            PotentialTerm::NonbondedCoulomb { .. }
        )),
        1
    );

    let pairwise = system.hamiltonian.pairwise.as_ref().unwrap();
    assert_eq!(pairwise.charges_e, [0.10, 0.10, -0.10, 0.10, -0.20]);
    assert_eq!(pairwise.type_indexes, [0, 1, 0, 1, 2]);
    assert_eq!(pairwise.excluded.len(), 6);
    let mixed = pairwise.lj_parameters(2, 0).unwrap();
    assert!((mixed.sigma.as_nm() - 0.325).abs() < 1.0e-14);
    assert!((mixed.epsilon_kj_per_mol - (0.20_f64 * 0.15).sqrt()).abs() < 1.0e-14);

    let exception = &system.topology.exceptions[0];
    assert_eq!(exception.first, AtomId::from_raw(0));
    assert_eq!(exception.second, AtomId::from_raw(3));
    assert_eq!(exception.charge_product_e2, Some(0.005));
    assert_eq!(exception.lj_sigma, Some(Length::new(0.31)));
    assert_eq!(exception.lj_epsilon_kj_per_mol, Some(0.08));

    let cell = system.cell.unwrap();
    assert_eq!(
        cell.vectors,
        [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]]
    );
    assert_eq!(cell.periodicity, [mol_core::Periodicity::Periodic; 3]);
    assert_eq!(
        system.hamiltonian.settings.boundary,
        BoundaryCondition::Periodic
    );
    assert_eq!(
        system.hamiltonian.settings.long_range_electrostatics,
        LongRangeElectrostatics::ReactionField
    );
    assert_eq!(system.hamiltonian.settings.cutoff, Some(Length::new(1.0)));
    assert_eq!(system.hamiltonian.settings.force_switch, ForceSwitch::None);
    assert_eq!(
        system.hamiltonian.settings.lj_potential_switch,
        PotentialSwitch::Switch
    );
    assert_eq!(
        system.hamiltonian.settings.coulomb_potential_switch,
        PotentialSwitch::None
    );
    assert_eq!(
        system.hamiltonian.settings.switch_distance,
        Some(Length::new(0.8))
    );
    assert_eq!(system.hamiltonian.settings.dielectric_constant, Some(1.0));
    assert_eq!(
        system
            .hamiltonian
            .settings
            .reaction_field_dielectric_constant,
        Some(1.0)
    );
}

#[test]
fn preserves_multiple_torsions_and_evaluates_zero_net_force() {
    let system = read_fixture();
    let mut torsions = system
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralPeriodic {
                periodicity,
                phase,
                force_constant_kj_per_mol,
                ..
            } => Some((*periodicity, phase.as_rad(), *force_constant_kj_per_mol)),
            _ => None,
        });
    let first = torsions.next().unwrap();
    let second = torsions.next().unwrap();
    assert_eq!(first.0, 3);
    assert!((first.1 - std::f64::consts::PI).abs() < 1.0e-12);
    assert_eq!(first.2, 2.0);
    assert_eq!(second.0, 1);
    assert_eq!(second.1, 0.0);
    assert_eq!(second.2, 1.0);
    assert!(torsions.next().is_none());

    let positions = [
        0.0, 0.0, 0.0, 0.10, 0.0, 0.0, 0.20, 0.10, 0.0, 0.25, 0.15, 0.08, 0.60, 0.50, 0.40,
    ];
    let evaluation = system.hamiltonian.evaluate_reference(&positions).unwrap();
    assert!(evaluation.energy_kj_per_mol.is_finite());
    for component in 0..3 {
        let net = (0..5)
            .map(|atom| evaluation.forces_kj_per_mol_nm[atom * 3 + component])
            .sum::<f64>();
        assert!(
            net.abs() < 1.0e-10,
            "net force component {component}: {net}"
        );
    }
}

#[test]
fn rejects_forcefield_templates_unknown_forces_and_unsupported_methods() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("system.xml");
    fs::write(&path, "<ForceField type=\"ForceField\"/>").unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());

    let mut fixture = fs::read_to_string(fixture_path()).unwrap();
    fs::write(
        &path,
        fixture.replace(
            "<Force type=\"CMMotionRemover\" version=\"1\" forceGroup=\"0\" name=\"center of mass\" frequency=\"1\"/>",
            "<Force type=\"CustomNonbondedForce\" version=\"1\"/>",
        ),
    )
    .unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());

    for method in [3, 5] {
        fixture = fs::read_to_string(fixture_path()).unwrap();
        fs::write(
            &path,
            fixture.replace("method=\"2\"", &format!("method=\"{method}\"")),
        )
        .unwrap();
        assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());
    }
}

#[test]
fn reads_and_round_trips_supported_virtual_site_types() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("virtual-sites.xml");
    fs::write(
        &path,
        concat!(
            "<System openmmVersion=\"8.5.2\" type=\"System\" version=\"1\">",
            "<PeriodicBoxVectors><A x=\"2\" y=\"0\" z=\"0\"/><B x=\"0\" y=\"2\" z=\"0\"/><C x=\"0\" y=\"0\" z=\"2\"/></PeriodicBoxVectors>",
            "<Particles>",
            "<Particle mass=\"16\"/>",
            "<Particle mass=\"1\"/>",
            "<Particle mass=\"1\"/>",
            "<Particle mass=\"0\"><TwoParticleAverageSite p1=\"0\" p2=\"1\" w1=\".7\" w2=\".3\"/></Particle>",
            "<Particle mass=\"0\"><ThreeParticleAverageSite p1=\"0\" p2=\"1\" p3=\"2\" w1=\".7\" w2=\".15\" w3=\".15\"/></Particle>",
            "<Particle mass=\"0\"><OutOfPlaneSite p1=\"0\" p2=\"1\" p3=\"2\" w12=\".1\" w13=\".2\" wc=\".3\"/></Particle>",
            "</Particles><Constraints/><Forces/>",
            "</System>",
        ),
    )
    .unwrap();
    let system = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    assert_eq!(system.topology.virtual_sites.len(), 3);
    assert_eq!(
        system.topology.virtual_sites[0].geometry,
        mol_model::VirtualSiteGeometry::Linear {
            weights: vec![0.7, 0.3],
        }
    );
    assert_eq!(
        system.topology.virtual_sites[1].geometry,
        mol_model::VirtualSiteGeometry::Linear {
            weights: vec![0.7, 0.15, 0.15],
        }
    );
    assert_eq!(
        system.topology.virtual_sites[2].geometry,
        mol_model::VirtualSiteGeometry::OutOfPlane {
            weights: [0.7, 0.1, 0.2],
            cross_coefficient: 0.3,
        }
    );
    let written = temp.path().join("written-vs.xml");
    OpenMMSystemWriter::write_path(&written, &system).unwrap();
    let reread = OpenMMSystemReader::read_path(&written, OpenMMReadOptions::default()).unwrap();
    assert_eq!(reread.topology.virtual_sites, system.topology.virtual_sites);
}

#[test]
fn local_coordinates_sites_round_trip() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("system.xml");
    // Serialized by OpenMM 8.5.2.
    let xml = r#"<?xml version="1.0" ?>
<System openmmVersion="8.5.2" type="System" version="1">
	<PeriodicBoxVectors><A x="2" y="0" z="0"/><B x="0" y="2" z="0"/><C x="0" y="0" z="2"/></PeriodicBoxVectors>
	<Particles>
		<Particle mass="12"/><Particle mass="12"/><Particle mass="12"/><Particle mass="12"/>
		<Particle mass="0">
			<LocalCoordinatesSite p1="0" p2="1" pos1="-.03" pos2="0" pos3="0" wo1="1" wo2="0" wx1="-1" wx2="1" wy1="-1" wy2="1"/>
		</Particle>
		<Particle mass="0">
			<LocalCoordinatesSite p1="0" p2="1" p3="2" pos1="-.03" pos2="0" pos3=".04" wo1="1" wo2="0" wo3="0" wx1="-1" wx2=".5" wx3=".5" wy1="-1" wy2="1" wy3="0"/>
		</Particle>
	</Particles>
	<Constraints/>
	<Forces/>
</System>"#;
    fs::write(&path, xml).unwrap();
    let system = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    let sites = &system.topology.virtual_sites;
    assert_eq!(sites.len(), 2);
    assert_eq!(sites[0].parents.len(), 2);
    assert_eq!(
        sites[1].geometry,
        mol_model::VirtualSiteGeometry::LocalFrame {
            origin: vec![1.0, 0.0, 0.0],
            x: vec![-1.0, 0.5, 0.5],
            y: vec![-1.0, 1.0, 0.0],
            position_nm: [-0.03, 0.0, 0.04],
        }
    );
}

#[test]
fn rejects_unsupported_virtual_sites_offsets_and_disabled_direct_space() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("system.xml");
    let fixture = fs::read_to_string(fixture_path()).unwrap();

    // The weights of a direction must add up to zero.
    fs::write(
        &path,
        fixture.replacen(
            "<Particle mass=\"12.011\"/>",
            "<Particle mass=\"0\"><LocalCoordinatesSite p1=\"1\" p2=\"2\" p3=\"3\" wo1=\"1\" wo2=\"0\" wo3=\"0\" wx1=\"-1\" wx2=\"1\" wx3=\"0.5\" wy1=\"-1\" wy2=\"0\" wy3=\"1\" pos1=\"0\" pos2=\"0\" pos3=\"0\"/></Particle>",
            1,
        ),
    )
    .unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());

    // Supported virtual site with nonzero mass must be rejected.
    fs::write(
        &path,
        fixture.replacen(
            "<Particle mass=\"12.011\"/>",
            "<Particle mass=\"12.011\"><TwoParticleAverageSite p1=\"1\" p2=\"2\" w1=\"0.5\" w2=\"0.5\"/></Particle>",
            1,
        ),
    )
    .unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());

    fs::write(
        &path,
        fixture.replace(
            "<GlobalParameters/>",
            "<GlobalParameters><Parameter name=\"x\" default=\"1\"/></GlobalParameters>",
        ),
    )
    .unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());

    fs::write(
        &path,
        fixture.replace("includeDirectSpace=\"1\"", "includeDirectSpace=\"0\""),
    )
    .unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());

    fs::write(
        &path,
        fixture.replace("</Bonds>", "</Bonds><UnknownSection/>"),
    )
    .unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());
}

#[test]
fn enforces_input_atom_term_and_pair_caps() {
    let options = OpenMMReadOptions {
        max_atoms: 4,
        ..OpenMMReadOptions::default()
    };
    assert!(OpenMMSystemReader::read_path(fixture_path(), options).is_err());

    let options = OpenMMReadOptions {
        max_terms: 1,
        ..OpenMMReadOptions::default()
    };
    assert!(OpenMMSystemReader::read_path(fixture_path(), options).is_err());

    let options = OpenMMReadOptions {
        max_nonbonded_pairs: 1,
        ..OpenMMReadOptions::default()
    };
    assert!(OpenMMSystemReader::read_path(fixture_path(), options).is_err());

    let options = OpenMMReadOptions {
        max_input_bytes: 1,
        ..OpenMMReadOptions::default()
    };
    assert!(OpenMMSystemReader::read_path(fixture_path(), options).is_err());
}

#[test]
fn no_cutoff_method_and_missing_nonbonded_force_are_explicit() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("system.xml");
    fs::write(
        &path,
        concat!(
            "<System type=\"System\" version=\"1\">",
            "<PeriodicBoxVectors><A x=\"2\" y=\"0\" z=\"0\"/><B x=\"0\" y=\"2\" z=\"0\"/><C x=\"0\" y=\"0\" z=\"2\"/></PeriodicBoxVectors>",
            "<Particles><Particle mass=\"12\"/><Particle mass=\"1\"/></Particles><Constraints/>",
            "<Forces><Force type=\"NonbondedForce\" version=\"4\" method=\"0\" cutoff=\"1\" useSwitchingFunction=\"false\" rfDielectric=\"1\" dispersionCorrection=\"0\" includeDirectSpace=\"true\">",
            "<GlobalParameters/><ParticleOffsets/><ExceptionOffsets/>",
            "<Particles><Particle q=\"0.1\" sig=\"0.3\" eps=\"0.2\"/><Particle q=\"-0.1\" sig=\"0.3\" eps=\"0.2\"/></Particles><Exceptions/>",
            "</Force></Forces></System>",
        ),
    )
    .unwrap();
    let system = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    assert_eq!(
        system.hamiltonian.settings.boundary,
        BoundaryCondition::NonPeriodic
    );
    assert_eq!(
        system.hamiltonian.settings.long_range_electrostatics,
        LongRangeElectrostatics::None
    );
    assert!(system.hamiltonian.settings.cutoff.is_none());

    fs::write(
        &path,
        concat!(
            "<System type=\"System\" version=\"1\">",
            "<Particles><Particle mass=\"12\"/><Particle mass=\"1\"/></Particles><Constraints/>",
            "<Forces><Force type=\"HarmonicBondForce\" version=\"2\"><Bonds><Bond p1=\"0\" p2=\"1\" d=\"0.1\" k=\"100\"/></Bonds></Force></Forces>",
            "</System>",
        ),
    )
    .unwrap();
    let system = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    assert!(system
        .warnings
        .iter()
        .any(|warning| warning.contains("no NonbondedForce")));
    assert_eq!(
        count_terms(&system, |term| matches!(
            term,
            PotentialTerm::NonbondedLj126 { .. }
        )),
        0
    );
}

#[test]
fn malformed_xml_and_invalid_switching_are_rejected() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("system.xml");
    fs::write(&path, "<System type=\"System\" version=\"1\">").unwrap();
    assert!(matches!(
        OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()),
        Err(MolError::Diagnostic { .. })
    ));

    let fixture = fs::read_to_string(fixture_path()).unwrap();
    fs::write(
        &path,
        fixture.replace("switchingDistance=\"0.8\"", "switchingDistance=\"1.0\""),
    )
    .unwrap();
    assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());
}

#[test]
fn ryckaert_bellemans_torsions_and_position_restraints_round_trip() {
    let mut system = read_fixture();
    let atoms = system
        .topology
        .dihedrals
        .first()
        .map(|dihedral| dihedral.atoms)
        .unwrap();
    system
        .hamiltonian
        .terms
        .push(PotentialTerm::DihedralRyckaertBellemans {
            atoms,
            coefficients_kj_per_mol: [1.0, 2.0, 3.0, 0.5, -1.5, 0.25],
            source: "test".to_owned(),
        });
    let plain = system.hamiltonian.terms.len();
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("system.xml");
    let parameters = |system: &mol_io::OpenMMSystem| {
        system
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
                    reference_nm,
                    ..
                } => Some((
                    atoms.to_vec(),
                    [*force_constants_kj_per_mol_nm2, *reference_nm].concat(),
                )),
                _ => None,
            })
            .collect::<Vec<_>>()
    };
    for (constants, parameter_count) in [([500.0; 3], 4), ([1000.0, 500.0, 0.0], 6)] {
        system.hamiltonian.terms.truncate(plain);
        for atom in [atoms[0], atoms[3]] {
            system
                .hamiltonian
                .terms
                .push(PotentialTerm::PositionRestraint {
                    atoms: [atom],
                    force_constants_kj_per_mol_nm2: constants,
                    reference_nm: [0.1, 0.2, 0.3],
                    source: "test".to_owned(),
                });
        }
        OpenMMSystemWriter::write_path(&path, &system).unwrap();
        let reread = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
        assert_eq!(parameters(&reread), parameters(&system));
        assert_eq!(
            reread.topology.dihedrals.len(),
            system.topology.dihedrals.len()
        );
        let text = std::fs::read_to_string(&path).unwrap();
        let force = text.split("CustomExternalForce").nth(1).unwrap();
        assert_eq!(force.matches("<Parameter ").count(), parameter_count);
    }

    // Another expression could mean anything.
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::write(&path, text.replace("energy=\"0.5*(kx", "energy=\"0.6*(kx")).unwrap();
    let error = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default())
        .unwrap_err()
        .to_string();
    assert!(error.contains("CustomExternalForce"), "{error}");
}

#[test]
fn flat_bottom_restraints_round_trip_in_every_form() {
    let mut system = read_fixture();
    let atom = system.structure.atoms[0].id;
    let plain = system.hamiltonian.terms.len();
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("system.xml");
    let restraints = |system: &mol_io::OpenMMSystem| {
        system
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
                    reference_nm,
                    ..
                } => Some((
                    atoms[0],
                    *axes,
                    [*radius_nm, *force_constant_kj_per_mol_nm2],
                    *inverted,
                    *reference_nm,
                )),
                _ => None,
            })
            .collect::<Vec<_>>()
    };
    let cell = Cell::orthogonal([3.0; 3], [Periodicity::Periodic; 3]).unwrap();
    for boundary in [BoundaryCondition::NonPeriodic, BoundaryCondition::Periodic] {
        system.hamiltonian.settings.boundary = boundary;
        if boundary == BoundaryCondition::Periodic {
            system.cell = Some(cell);
        }
        for (axes, parameter_count) in [([true; 3], 6), ([true, false, true], 9)] {
            system.hamiltonian.terms.truncate(plain);
            for (radius_nm, inverted) in [(0.1, false), (0.25, true)] {
                system
                    .hamiltonian
                    .terms
                    .push(PotentialTerm::FlatBottomRestraint {
                        atoms: [atom],
                        axes,
                        radius_nm,
                        inverted,
                        force_constant_kj_per_mol_nm2: 750.0,
                        reference_nm: [0.1, 0.2, 0.3],
                        source: "test".to_owned(),
                    });
            }
            OpenMMSystemWriter::write_path(&path, &system).unwrap();
            let reread =
                OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
            assert_eq!(restraints(&reread), restraints(&system));
            assert_eq!(restraints(&reread).len(), 2);
            let text = fs::read_to_string(&path).unwrap();
            let force = text.split("CustomExternalForce").nth(1).unwrap();
            assert_eq!(force.matches("<Parameter ").count(), parameter_count);
        }
    }
}

#[test]
fn tabulated_torsions_round_trip_with_one_force_per_table() {
    let mut system = read_fixture();
    let atoms = system.topology.dihedrals[0].atoms;
    let table = |shift: f64| {
        TorsionTable::new(
            vec![1.0 + shift, -2.0, 0.1, 1.0 + shift],
            vec![0.3, 1.0 / 3.0, -0.7, 0.3],
        )
        .unwrap()
    };
    system.hamiltonian.torsion_tables = vec![table(0.0), table(0.5)];
    for (table, scale) in [(1, 2.0), (0, -0.25), (1, 0.1)] {
        system
            .hamiltonian
            .terms
            .push(PotentialTerm::DihedralTabulated {
                atoms,
                table,
                scale,
                source: "test".to_owned(),
            });
    }
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("system.xml");
    OpenMMSystemWriter::write_path(&path, &system).unwrap();
    let text = fs::read_to_string(&path).unwrap();
    assert_eq!(text.matches("type=\"CustomCompoundBondForce\"").count(), 2);
    let reread = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    let mut terms = reread
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralTabulated {
                atoms: found,
                table,
                scale,
                ..
            } => {
                assert_eq!(*found, atoms);
                Some((*table, *scale))
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    terms.sort_by(|left, right| left.partial_cmp(right).unwrap());
    assert_eq!(terms, [(0, -0.25), (1, 0.1), (1, 2.0)]);
    for (left, right) in reread
        .hamiltonian
        .torsion_tables
        .iter()
        .zip(&system.hamiltonian.torsion_tables)
    {
        assert_eq!(left.energies_kj_per_mol, right.energies_kj_per_mol);
        for (left, right) in left
            .slopes_kj_per_mol_rad
            .iter()
            .zip(&right.slopes_kj_per_mol_rad)
        {
            assert!((left - right).abs() < 1.0e-15);
        }
    }
    // Other expressions and curves with steps are not read as something they are not.
    let first = text.find("<Value v=\"").unwrap();
    let mut stepped = text.clone();
    stepped.replace_range(first + 10..first + 11, "7");
    for changed in [
        text.replace("e=x-i", "e=x+i"),
        text.replace("x=3*", "x=4*"),
        stepped,
    ] {
        fs::write(&path, changed).unwrap();
        assert!(OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).is_err());
    }
}
