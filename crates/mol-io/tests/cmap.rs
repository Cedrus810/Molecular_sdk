#![allow(clippy::unwrap_used, clippy::expect_used)]

//! CMAP reading and writing through the three engine formats.
//!
//! Except for the serialized OpenMM text, these are self-consistency checks
//! (read, write, read back, same energy). The grid origin and index order are
//! checked against the real engines by `cargo xtask validate-engines`.

use std::path::{Path, PathBuf};

use mol_io::{
    AmberReadOptions, AmberSystem, AmberSystemReader, AmberTopologyReader, AmberTopologyWriter,
    GromacsMdp, GromacsReadOptions, GromacsSystem, GromacsSystemWriter, GromacsTopologyReader,
    OpenMMReadOptions, OpenMMSystem, OpenMMSystemReader, OpenMMSystemWriter,
};
use mol_model::{BoundaryCondition, Hamiltonian, LongRangeElectrostatics, PotentialTerm};

const KCAL_TO_KJ: f64 = 4.184;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/amber")
        .join(name)
}

fn read_ff19sb() -> AmberSystem {
    let mut system = AmberSystemReader::read_paths(
        fixture("ff19sb-ala.prmtop"),
        fixture("ff19sb-ala.inpcrd"),
        AmberReadOptions::default(),
    )
    .unwrap();
    let settings = &mut system.topology.hamiltonian.settings;
    settings.boundary = BoundaryCondition::NonPeriodic;
    settings.long_range_electrostatics = LongRangeElectrostatics::None;
    settings.cutoff = None;
    system
}

fn cmap_energy(hamiltonian: &Hamiltonian, positions: &[f64]) -> f64 {
    let mut cmap_only = hamiltonian.clone();
    cmap_only.pairwise = None;
    cmap_only
        .terms
        .retain(|term| matches!(term, PotentialTerm::Cmap { .. }));
    cmap_only
        .evaluate_reference(positions)
        .unwrap()
        .energy_kj_per_mol
}

fn total_energy(hamiltonian: &Hamiltonian, positions: &[f64]) -> f64 {
    hamiltonian
        .evaluate_reference(positions)
        .unwrap()
        .energy_kj_per_mol
}

fn assert_same_cmap(actual: &Hamiltonian, expected: &Hamiltonian, tolerance: f64) {
    assert_eq!(actual.cmap_grids.len(), expected.cmap_grids.len());
    for (actual, expected) in actual.cmap_grids.iter().zip(&expected.cmap_grids) {
        assert_eq!(actual.size, expected.size);
        for (actual, expected) in actual
            .energies_kj_per_mol
            .iter()
            .zip(&expected.energies_kj_per_mol)
        {
            assert!(
                (actual - expected).abs() <= tolerance,
                "{actual} vs {expected}"
            );
        }
    }
}

#[test]
fn amber_reader_reads_the_ff19sb_cmap() {
    let system = read_ff19sb();
    let hamiltonian = &system.topology.hamiltonian;
    assert_eq!(hamiltonian.cmap_grids.len(), 1);
    let grid = &hamiltonian.cmap_grids[0];
    assert_eq!(grid.size, 24);
    assert_eq!(grid.energies_kj_per_mol.len(), 24 * 24);
    assert!((grid.energies_kj_per_mol[0] - -0.40490 * KCAL_TO_KJ).abs() < 1.0e-12);
    assert!((grid.energies_kj_per_mol[1] - -0.91563 * KCAL_TO_KJ).abs() < 1.0e-12);

    let cmaps = hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::Cmap { atoms, grid, .. } => {
                Some((atoms.map(|atom| atom.index()), *grid))
            }
            _ => None,
        })
        .collect::<Vec<_>>();
    // CMAP_INDEX is one-based: 5 7 9 15 17 type 1.
    assert_eq!(cmaps, vec![([4, 6, 8, 14, 16], 0)]);
}

#[test]
fn amber_writer_round_trips_cmap() {
    let system = read_ff19sb();
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("rewritten.prmtop");
    AmberTopologyWriter::write_path(&path, &system.topology).unwrap();
    let rewritten = AmberTopologyReader::read_path(&path, AmberReadOptions::default()).unwrap();
    // The prmtop keeps five decimals in kcal/mol.
    assert_same_cmap(
        &rewritten.hamiltonian,
        &system.topology.hamiltonian,
        1.0e-5 * KCAL_TO_KJ,
    );
    let positions = system.coordinates.frame.positions();
    let before = cmap_energy(&system.topology.hamiltonian, positions);
    let after = cmap_energy(&rewritten.hamiltonian, positions);
    assert!(before.abs() > 1.0e-6, "CMAP energy should be nonzero");
    assert!((before - after).abs() < 1.0e-4, "{before} vs {after}");
}

#[test]
fn gromacs_writer_round_trips_cmap() {
    let amber = read_ff19sb();
    let positions = amber.coordinates.frame.positions().to_vec();
    let mut hamiltonian = amber.topology.hamiltonian.clone();
    hamiltonian.settings.cutoff = Some(mol_core::Length::new(5.0));
    let system = GromacsSystem {
        structure: amber.topology.structure.clone(),
        topology: amber.topology.topology.clone(),
        hamiltonian,
        cell: None,
        coordinates: Some(amber.coordinates.frame.clone()),
        system_name: Some("ff19SB CMAP".to_owned()),
    };
    let temp = tempfile::tempdir().unwrap();
    let top = temp.path().join("cmap.top");
    let gro = temp.path().join("cmap.gro");
    let mdp = temp.path().join("cmap.mdp");
    GromacsSystemWriter::write_paths(&top, &gro, &mdp, &system).unwrap();
    let text = std::fs::read_to_string(&top).unwrap();
    assert!(text.contains("[ cmaptypes ]"));
    assert!(text.contains("[ cmap ]"));

    let mut reread = GromacsTopologyReader::read_path(&top, GromacsReadOptions::default()).unwrap();
    reread
        .apply_mdp(&GromacsMdp::read_path(&mdp).unwrap())
        .unwrap();
    assert_same_cmap(&reread.hamiltonian, &system.hamiltonian, 1.0e-9);
    let reread_atoms = reread
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::Cmap { atoms, .. } => Some(atoms.map(|atom| atom.index())),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(reread_atoms, vec![[4, 6, 8, 14, 16]]);
    // GROMACS keeps GRO coordinates to 0.001 nm, so compare on the source positions.
    let before = total_energy(&system.hamiltonian, &positions);
    let after = total_energy(&reread.hamiltonian, &positions);
    assert!((before - after).abs() < 1.0e-6, "{before} vs {after}");
}

#[test]
fn openmm_writer_round_trips_cmap_in_half_period_layout() {
    let amber = read_ff19sb();
    let positions = amber.coordinates.frame.positions().to_vec();
    let system = OpenMMSystem {
        structure: amber.topology.structure.clone(),
        topology: amber.topology.topology.clone(),
        hamiltonian: amber.topology.hamiltonian.clone(),
        cell: None,
        warnings: Vec::new(),
        force_types: Vec::new(),
    };
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("cmap.xml");
    OpenMMSystemWriter::write_path(&path, &system).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains("CMAPTorsionForce"));
    assert_eq!(text.matches("<Energy e=\"").count(), 24 * 24);

    // The first OpenMM value is the (0, 0) point: grid index (12, 12) here.
    let grid = &system.hamiltonian.cmap_grids[0];
    let origin = grid.energies_kj_per_mol[12 * 24 + 12];
    let omm = grid.to_openmm_layout().unwrap();
    assert_eq!(omm[0], origin);

    let reread = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    assert_same_cmap(&reread.hamiltonian, &system.hamiltonian, 0.0);
    let before = total_energy(&system.hamiltonian, &positions);
    let after = total_energy(&reread.hamiltonian, &positions);
    assert!((before - after).abs() < 1.0e-6, "{before} vs {after}");
}

#[test]
fn openmm_reader_rejects_cmap_with_unshared_dihedral_atoms() {
    let amber = read_ff19sb();
    let system = OpenMMSystem {
        structure: amber.topology.structure.clone(),
        topology: amber.topology.topology.clone(),
        hamiltonian: amber.topology.hamiltonian.clone(),
        cell: None,
        warnings: Vec::new(),
        force_types: Vec::new(),
    };
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("cmap.xml");
    OpenMMSystemWriter::write_path(&path, &system).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let broken = text.replace("b1=\"6\"", "b1=\"7\"");
    assert_ne!(text, broken);
    let broken_path = temp.path().join("broken.xml");
    std::fs::write(&broken_path, broken).unwrap();
    assert!(OpenMMSystemReader::read_path(&broken_path, OpenMMReadOptions::default()).is_err());
}

/// Serialized by OpenMM 8.5.2 from a 4 x 4 map holding 0, 1, ..., 15.
const OPENMM_SERIALIZED: &str = r#"<?xml version="1.0" ?>
<System openmmVersion="8.5.2" type="System" version="1">
	<PeriodicBoxVectors>
		<A x="2" y="0" z="0"/>
		<B x="0" y="2" z="0"/>
		<C x="0" y="0" z="2"/>
	</PeriodicBoxVectors>
	<Particles>
		<Particle mass="12"/>
		<Particle mass="12"/>
		<Particle mass="12"/>
		<Particle mass="12"/>
		<Particle mass="12"/>
	</Particles>
	<Constraints/>
	<Forces>
		<Force forceGroup="0" name="CMAPTorsionForce" type="CMAPTorsionForce" usesPeriodic="0" version="2">
			<Maps>
				<Map size="4">
					<Energy e="0"/>
					<Energy e="1"/>
					<Energy e="2"/>
					<Energy e="3"/>
					<Energy e="4"/>
					<Energy e="5"/>
					<Energy e="6"/>
					<Energy e="7"/>
					<Energy e="8"/>
					<Energy e="9"/>
					<Energy e="10"/>
					<Energy e="11"/>
					<Energy e="12"/>
					<Energy e="13"/>
					<Energy e="14"/>
					<Energy e="15"/>
				</Map>
			</Maps>
			<Torsions>
				<Torsion a1="0" a2="1" a3="2" a4="3" b1="1" b2="2" b3="3" b4="4" map="0"/>
			</Torsions>
		</Force>
		<Force alpha="0" cutoff="1" dispersionCorrection="0" ewaldTolerance=".0005" exceptionsUsePeriodic="0" forceGroup="0" includeDirectSpace="1" ljAlpha="0" ljnx="0" ljny="0" ljnz="0" method="0" name="NonbondedForce" nx="0" ny="0" nz="0" recipForceGroup="-1" rfDielectric="78.3" switchingDistance="-1" type="NonbondedForce" useSwitchingFunction="0" version="4">
			<GlobalParameters/>
			<ParticleOffsets/>
			<ExceptionOffsets/>
			<Particles>
				<Particle eps="0" q="0" sig="1"/>
				<Particle eps="0" q="0" sig="1"/>
				<Particle eps="0" q="0" sig="1"/>
				<Particle eps="0" q="0" sig="1"/>
				<Particle eps="0" q="0" sig="1"/>
			</Particles>
			<Exceptions/>
		</Force>
	</Forces>
</System>
"#;

#[test]
fn openmm_reader_reads_cmap_serialized_by_openmm() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("system.xml");
    std::fs::write(&path, OPENMM_SERIALIZED).unwrap();
    let system = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    let grid = &system.hamiltonian.cmap_grids[0];
    assert_eq!(grid.size, 4);
    // OpenMM index = phi + 4 * psi from 0 degrees; the IR is psi + 4 * phi from -180.
    assert_eq!(grid.energies_kj_per_mol[2 * 4 + 2], 0.0);
    assert_eq!(grid.energies_kj_per_mol[3 * 4 + 2], 1.0);
    assert_eq!(grid.energies_kj_per_mol[2 * 4 + 3], 4.0);
    assert_eq!(grid.energies_kj_per_mol[0], 10.0);
}
