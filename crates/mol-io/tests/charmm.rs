#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::path::{Path, PathBuf};

use mol_io::{
    AmberReadOptions, AmberSystemReader, AmberSystemWriter, CharmmCrdReader, CharmmReadOptions,
    CharmmSystemReader, OpenMMReadOptions, OpenMMSystemReader, OpenMMSystemWriter,
};
use mol_model::{BoundaryCondition, LongRangeElectrostatics, PotentialTerm};

fn fixture_directory() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/charmm")
}

fn read_fixture() -> mol_io::CharmmSystem {
    let directory = fixture_directory();
    CharmmSystemReader::read_paths(
        directory.join("chain.psf"),
        directory.join("chain.crd"),
        &[directory.join("chain.prm")],
        CharmmReadOptions::default(),
    )
    .unwrap()
}

#[test]
fn reads_psf_parameters_crd_and_materializes_charmm_terms() {
    let system = read_fixture();
    assert_eq!(system.structure.atoms.len(), 4);
    assert_eq!(system.topology.bonds.len(), 3);
    assert_eq!(system.topology.angles.len(), 1);
    assert_eq!(system.topology.dihedrals.len(), 2);
    assert_eq!(system.hamiltonian.terms.len(), 8);
    assert_eq!(system.coordinates.particle_count(), 4);
    assert!((system.coordinates.positions()[0] - 0.0).abs() < 1e-12);
    assert!((system.coordinates.positions()[3] - 0.15).abs() < 1e-12);
    assert_eq!(
        system.hamiltonian.settings.boundary,
        BoundaryCondition::NonPeriodic
    );
    assert_eq!(
        system.hamiltonian.settings.long_range_electrostatics,
        LongRangeElectrostatics::None
    );

    let angle = system
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::AngleHarmonic {
                force_constant_kj_per_mol_rad2,
                ..
            } => Some(*force_constant_kj_per_mol_rad2),
            _ => None,
        })
        .unwrap();
    // The file lists this angle twice; OpenMM and ParmEd also keep the later one.
    assert!((angle - 51.0 * 4.184 * 2.0).abs() < 1e-12);

    let urey = system
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::UreyBradley {
                force_constant_kj_per_mol_nm2,
                equilibrium,
                ..
            } => Some((*force_constant_kj_per_mol_nm2, equilibrium.as_nm())),
            _ => None,
        })
        .unwrap();
    assert!((urey.0 - 21.0 * 4.184 * 200.0).abs() < 1e-10);
    assert!((urey.1 - 0.026).abs() < 1e-12);

    assert!(system
        .hamiltonian
        .terms
        .iter()
        .any(|term| matches!(term, PotentialTerm::ImproperHarmonic { .. })));
    assert!(system
        .hamiltonian
        .terms
        .iter()
        .any(|term| matches!(term, PotentialTerm::DihedralPeriodic { .. })));

    let pairwise = system.hamiltonian.pairwise.as_ref().unwrap();
    let pair = pairwise.lj_parameters(0, pairwise.type_count - 1).unwrap();
    assert!((pair.epsilon_kj_per_mol - 0.07 * 4.184).abs() < 1e-12);
    assert!((pair.sigma.as_nm() - 0.24 * 2.0_f64.powf(-1.0 / 6.0)).abs() < 1e-12);
    let exception = &system.topology.exceptions[0];
    let epsilon = exception.lj_epsilon_kj_per_mol.unwrap();
    assert!((epsilon - 0.07 * 4.184).abs() < 1e-12);
    assert_eq!(exception.lj_sigma.unwrap().as_nm(), pair.sigma.as_nm());
}

#[test]
fn finite_difference_matches_charmm_reference_energy_and_forces() {
    let system = read_fixture();
    let positions = system.coordinates.positions().to_vec();
    let reference = system
        .hamiltonian
        .evaluate_reference_with_topology(&positions, &system.topology)
        .unwrap();
    let step = 1e-6;
    for (index, force) in reference.forces_kj_per_mol_nm.iter().enumerate() {
        let mut plus = positions.clone();
        let mut minus = positions.clone();
        plus[index] += step;
        minus[index] -= step;
        let plus = system
            .hamiltonian
            .evaluate_reference_with_topology(&plus, &system.topology)
            .unwrap();
        let minus = system
            .hamiltonian
            .evaluate_reference_with_topology(&minus, &system.topology)
            .unwrap();
        let derivative = (plus.energy_kj_per_mol - minus.energy_kj_per_mol) / (2.0 * step);
        assert!(
            (derivative + force).abs() < 1e-4,
            "coordinate {index}: energy derivative {derivative}, force {force}"
        );
    }
    assert!(reference.energy_kj_per_mol.is_finite());
}

#[test]
fn openmm_chamber_writer_round_trips_urey_improper_and_nbfix() {
    let charmm = read_fixture();
    let system = mol_io::OpenMMSystem {
        structure: charmm.structure.clone(),
        topology: charmm.topology.clone(),
        hamiltonian: charmm.hamiltonian.clone(),
        cell: None,
        warnings: Vec::new(),
        force_types: Vec::new(),
    };
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("charmm.xml");
    OpenMMSystemWriter::write_path(&path, &system).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.contains("name=\"urey_bradley\""));
    assert!(text.contains("type=\"CustomTorsionForce\""));
    assert!(text.contains("type=\"CustomNonbondedForce\""));
    assert!(text.contains("name=\"acoef\""));
    assert!(text.contains("name=\"bcoef\""));

    let reread = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    assert_eq!(reread.structure.atoms.len(), 4);
    assert_eq!(reread.topology.angles.len(), 1);
    assert_eq!(reread.topology.dihedrals.len(), 2);
    assert_eq!(reread.topology.exceptions.len(), 1);
    assert!(reread
        .hamiltonian
        .terms
        .iter()
        .any(|term| matches!(term, PotentialTerm::UreyBradley { .. })));
    assert!(reread
        .hamiltonian
        .terms
        .iter()
        .any(|term| matches!(term, PotentialTerm::ImproperHarmonic { .. })));
    let positions = charmm.coordinates.positions();
    let before = charmm
        .hamiltonian
        .evaluate_reference_with_topology(positions, &charmm.topology)
        .unwrap();
    let after = reread
        .hamiltonian
        .evaluate_reference_with_topology(positions, &reread.topology)
        .unwrap();
    assert!((before.energy_kj_per_mol - after.energy_kj_per_mol).abs() < 1.0e-10);
    for (before, after) in before
        .forces_kj_per_mol_nm
        .iter()
        .zip(&after.forces_kj_per_mol_nm)
    {
        assert!((before - after).abs() < 1.0e-10);
    }

    let broken = text.replace(
        "k*min(dtheta, 2*pi-dtheta)^2; dtheta = abs(theta-theta0);pi = 3.141593;",
        "k*(theta-theta0)^2",
    );
    let broken_path = temp.path().join("broken.xml");
    std::fs::write(&broken_path, broken).unwrap();
    assert!(OpenMMSystemReader::read_path(&broken_path, OpenMMReadOptions::default()).is_err());
}

#[test]
fn rejects_numeric_psf_atom_types_and_drude_files() {
    let directory = fixture_directory();
    let crd = directory.join("chain.crd");
    let psf = directory.join("chain.psf");
    let text = std::fs::read_to_string(&psf).unwrap();
    let numeric = text.replace("C1      C1", "C1       1");
    let temp = tempfile::tempdir().unwrap();
    let numeric_path = temp.path().join("numeric.psf");
    std::fs::write(&numeric_path, numeric).unwrap();
    assert!(CharmmSystemReader::read_paths(
        &numeric_path,
        &crd,
        &[directory.join("chain.prm")],
        CharmmReadOptions::default(),
    )
    .is_err());

    let drude = text.replace("PSF XPLOR", "PSF XPLOR DRUDE");
    let drude_path = temp.path().join("drude.psf");
    std::fs::write(&drude_path, drude).unwrap();
    assert!(CharmmSystemReader::read_paths(
        &drude_path,
        &crd,
        &[directory.join("chain.prm")],
        CharmmReadOptions::default(),
    )
    .is_err());
}

fn term_energy(system: &mol_io::CharmmSystem, predicate: impl Fn(&PotentialTerm) -> bool) -> f64 {
    let mut hamiltonian = system.hamiltonian.clone();
    hamiltonian.terms.retain(|term| predicate(term));
    hamiltonian.pairwise = None;
    hamiltonian
        .evaluate_reference(system.coordinates.positions())
        .unwrap()
        .energy_kj_per_mol
}

#[test]
#[ignore = "requires MOL_CHARMM_GUI_DIR pointing to a CHARMM-GUI job with step1_pdbreader PSF/CRD"]
fn real_charmm_gui_matches_frozen_openmm_reference() {
    let root = std::path::PathBuf::from(
        std::env::var_os("MOL_CHARMM_GUI_DIR").expect("set MOL_CHARMM_GUI_DIR to run this test"),
    );
    let toppar = root.join("toppar");
    let system = CharmmSystemReader::read_paths(
        root.join("step1_pdbreader.psf"),
        root.join("step1_pdbreader.crd"),
        &[
            toppar.join("par_all36m_prot.prm"),
            toppar.join("top_all36_prot.rtf"),
            toppar.join("par_all36_lipid.prm"),
            toppar.join("top_all36_lipid.rtf"),
            toppar.join("toppar_water_ions.str"),
        ],
        CharmmReadOptions::default(),
    )
    .unwrap();
    assert_eq!(system.structure.atoms.len(), 8647);
    assert_eq!(system.topology.bonds.len(), 8785);
    assert_eq!(system.topology.angles.len(), 15844);
    assert_eq!(system.topology.dihedrals.len(), 24640);

    let positions = system.coordinates.positions();
    let references = [
        (
            "bond",
            2485.3480,
            term_energy(&system, |term| {
                matches!(term, PotentialTerm::BondHarmonic { .. })
            }),
        ),
        (
            "angle",
            4161.7582,
            term_energy(&system, |term| {
                matches!(term, PotentialTerm::AngleHarmonic { .. })
            }),
        ),
        (
            "urey_bradley",
            452.3601,
            term_energy(&system, |term| {
                matches!(term, PotentialTerm::UreyBradley { .. })
            }),
        ),
        (
            "dihedral",
            20050.6157,
            term_energy(&system, |term| {
                matches!(term, PotentialTerm::DihedralPeriodic { .. })
            }),
        ),
        (
            "improper",
            50.8560,
            term_energy(&system, |term| {
                matches!(term, PotentialTerm::ImproperHarmonic { .. })
            }),
        ),
        (
            "cmap",
            358.9961,
            term_energy(&system, |term| matches!(term, PotentialTerm::Cmap { .. })),
        ),
    ];
    for (name, expected, actual) in references {
        assert!(
            (actual - expected).abs() <= 0.2,
            "{name}: SDK {actual}, OpenMM {expected}"
        );
    }

    let mut pairwise = system.hamiltonian.clone();
    pairwise.terms.clear();
    let ordinary = pairwise
        .evaluate_reference(positions)
        .unwrap()
        .energy_kj_per_mol;
    let exceptions = term_energy(&system, |term| {
        matches!(
            term,
            PotentialTerm::NonbondedLj126 { .. } | PotentialTerm::NonbondedCoulomb { .. }
        )
    });
    let nonbonded = ordinary + exceptions;
    let expected = -6748.6705 + 26012.4427;
    assert!(
        (nonbonded - expected).abs() <= 5.0,
        "nonbonded: SDK {nonbonded}, OpenMM {expected}"
    );
}

fn salt_bridge(name: &str) -> PathBuf {
    fixture_directory().join(format!("salt-bridge.{name}"))
}

fn read_salt_bridge() -> mol_io::CharmmSystem {
    CharmmSystemReader::read_paths(
        salt_bridge("psf"),
        salt_bridge("crd"),
        &[salt_bridge("prm")],
        CharmmReadOptions::default(),
    )
    .unwrap()
}

/// Energies in kcal/mol: bond, angle, Urey-Bradley, dihedral, improper, CMAP,
/// 1-4 LJ, 1-4 Coulomb, LJ, Coulomb.
fn components(hamiltonian: &mol_model::Hamiltonian, positions: &[f64]) -> [f64; 10] {
    let index = |term: &PotentialTerm| match term {
        PotentialTerm::BondHarmonic { .. } => 0,
        PotentialTerm::AngleHarmonic { .. } => 1,
        PotentialTerm::UreyBradley { .. } => 2,
        PotentialTerm::DihedralPeriodic { .. } => 3,
        PotentialTerm::DihedralRyckaertBellemans { .. }
        | PotentialTerm::DihedralTabulated { .. }
        | PotentialTerm::PositionRestraint { .. }
        | PotentialTerm::FlatBottomRestraint { .. } => {
            unreachable!("CHARMM has no such term")
        }
        PotentialTerm::ImproperHarmonic { .. } => 4,
        PotentialTerm::Cmap { .. } => 5,
        PotentialTerm::NonbondedLj126 { .. } => 6,
        PotentialTerm::NonbondedCoulomb { .. } => 7,
    };
    let energy = |hamiltonian: &mol_model::Hamiltonian| {
        hamiltonian
            .evaluate_reference(positions)
            .unwrap()
            .energy_kj_per_mol
            / 4.184
    };
    let mut result = [0.0; 10];
    for (kind, value) in result.iter_mut().take(8).enumerate() {
        let mut part = hamiltonian.clone();
        part.pairwise = None;
        part.terms.retain(|term| index(term) == kind);
        *value = energy(&part);
    }
    let mut pairs = hamiltonian.clone();
    pairs.terms.clear();
    let total = energy(&pairs);
    pairs.pairwise.as_mut().unwrap().charges_e.fill(0.0);
    result[8] = energy(&pairs);
    result[9] = total - result[8];
    result
}

fn assert_components(actual: [f64; 10], expected: [f64; 10], tolerance: f64) {
    for (index, (actual, expected)) in actual.iter().zip(expected).enumerate() {
        assert!(
            (actual - expected).abs() <= tolerance,
            "component {index}: {actual} {expected}"
        );
    }
}

/// Computed by OpenMM 8.5.2 from the same PSF and the complete
/// `par_all36m_prot.prm`, printed with four decimals.
const OPENMM_COMPONENTS: [f64; 10] = [
    14.1462, 37.6931, 3.0470, 92.7326, 0.6817, 5.7382, 13.0637, -348.3235, -28.7507, -262.1411,
];

#[test]
fn psf_energy_terms_match_openmm() {
    let system = read_salt_bridge();
    let actual = components(&system.hamiltonian, system.coordinates.positions());
    assert_components(actual, OPENMM_COMPONENTS, 1.6e-4);
}

/// The file was written by ParmEd 4.3.1, which stores CHARMM energies by scaling
/// the charges; sander 24 printed the bonded and LJ terms.
#[test]
fn chamber_energy_terms_match_sander_and_survive_rewriting() {
    let options = AmberReadOptions::default;
    let system =
        AmberSystemReader::read_paths(salt_bridge("prmtop"), salt_bridge("rst7"), options())
            .unwrap();
    let positions = system.coordinates.frame.positions();
    let actual = components(&system.topology.hamiltonian, positions);
    let mut expected = OPENMM_COMPONENTS;
    for index in [7, 9] {
        expected[index] *= 332.0716 / 332.0522173;
    }
    assert_components(actual, expected, 2.0e-4);

    let temp = tempfile::tempdir().unwrap();
    let paths = [temp.path().join("w.prmtop"), temp.path().join("w.inpcrd")];
    let mut writable = system.clone();
    for (index, chain) in writable.topology.structure.chains.iter_mut().enumerate() {
        chain.source_id = Some(format!("amber-{index}-{}", chain.name));
    }
    AmberSystemWriter::write_paths(&paths[0], &paths[1], &writable).unwrap();
    let text = std::fs::read_to_string(&paths[0]).unwrap();
    for flag in [
        "CTITLE",
        "FORCE_FIELD_TYPE",
        "CHARMM_UREY_BRADLEY",
        "CHARMM_IMPROPERS",
        "CHARMM_CMAP_INDEX",
        "LENNARD_JONES_14_ACOEF",
    ] {
        assert!(text.contains(&format!("%FLAG {flag}\n")), "{flag}");
    }
    let again = AmberSystemReader::read_paths(&paths[0], &paths[1], options()).unwrap();
    assert_components(
        components(&again.topology.hamiltonian, positions),
        actual,
        1.0e-5,
    );
}

/// Expected strings follow XML that OpenMM itself wrote for a CHARMM system.
#[test]
fn openmm_custom_forces_use_the_conventions_of_their_expressions() {
    let charmm = read_salt_bridge();
    let mut system = mol_io::OpenMMSystem {
        structure: charmm.structure.clone(),
        topology: charmm.topology.clone(),
        hamiltonian: charmm.hamiltonian.clone(),
        cell: None,
        warnings: Vec::new(),
        force_types: Vec::new(),
    };
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("system.xml");
    OpenMMSystemWriter::write_path(&path, &system).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let attribute = |section: &str, name: &str| -> f64 {
        let section = &text[text.find(section).unwrap()..];
        let start = section.find(&format!("{name}=\"")).unwrap() + name.len() + 2;
        section[start..].split('"').next().unwrap().parse().unwrap()
    };
    let improper = charmm
        .hamiltonian
        .terms
        .iter()
        .find_map(|term| match term {
            PotentialTerm::ImproperHarmonic {
                force_constant_kj_per_mol_rad2,
                ..
            } => Some(*force_constant_kj_per_mol_rad2),
            _ => None,
        })
        .unwrap();
    assert!((attribute("<Torsion p1=", "param1") - improper / 2.0).abs() < 1e-9);
    let pairwise = charmm.hamiltonian.pairwise.as_ref().unwrap();
    let own = pairwise.lj_parameters(0, 0).unwrap();
    let sigma6 = own.sigma.as_nm().powi(6);
    let a = attribute("name=\"acoef\"", "<Value v");
    let b = attribute("name=\"bcoef\"", "<Value v");
    assert!((a * a - 4.0 * own.epsilon_kj_per_mol * sigma6 * sigma6).abs() < 1e-12 * a * a);
    assert!((b - 4.0 * own.epsilon_kj_per_mol * sigma6).abs() < 1e-12 * b);

    // CustomNonbondedForce has no PME method; 2 is CutoffPeriodic.
    system.cell =
        Some(mol_core::Cell::orthogonal([4.0; 3], [mol_core::Periodicity::Periodic; 3]).unwrap());
    let settings = &mut system.hamiltonian.settings;
    settings.boundary = BoundaryCondition::Periodic;
    settings.long_range_electrostatics = LongRangeElectrostatics::Pme;
    settings.cutoff = Some(mol_core::Length::new(1.0));
    OpenMMSystemWriter::write_path(&path, &system).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    let custom = &text[text.find("type=\"CustomNonbondedForce\"").unwrap()..];
    assert!(custom.contains("name=\"nbfix\" method=\"2\" cutoff=\"1\""));
    let reread = OpenMMSystemReader::read_path(&path, OpenMMReadOptions::default()).unwrap();
    let before = components(&charmm.hamiltonian, charmm.coordinates.positions());
    let after = components(&reread.hamiltonian, charmm.coordinates.positions());
    assert_components(after, before, 1e-9);
}

fn lj_between(system: &mol_io::CharmmSystem, first: usize, second: usize) -> (f64, f64) {
    let pairwise = system.hamiltonian.pairwise.as_ref().unwrap();
    let lj = pairwise
        .lj_parameters(pairwise.type_indexes[first], pairwise.type_indexes[second])
        .unwrap();
    (lj.sigma.as_nm(), lj.epsilon_kj_per_mol / 4.184)
}

/// Stream files such as `toppar_water_ions.str` hold several parameter blocks,
/// each closed by END, with NBFIX pairs in any order.
#[test]
fn later_blocks_and_files_extend_and_replace_parameters() {
    let directory = fixture_directory();
    let base = directory.join("chain.prm");
    let read = |extra: &str| {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("extra.str");
        std::fs::write(&path, extra).unwrap();
        CharmmSystemReader::read_paths(
            directory.join("chain.psf"),
            directory.join("chain.crd"),
            &[base.clone(), path],
            CharmmReadOptions::default(),
        )
    };
    let psf = std::fs::read_to_string(directory.join("chain.psf")).unwrap();
    let types = psf
        .lines()
        .skip_while(|line| !line.contains("!NATOM"))
        .skip(1)
        .take(4)
        .map(|line| line.split_whitespace().nth(5).unwrap().to_owned())
        .collect::<Vec<_>>();
    let mut ends = [types[0].clone(), types[3].clone()];
    ends.sort();
    let [low, high] = ends;
    let rmin = |sigma_nm: f64| sigma_nm * 10.0 * 2.0_f64.powf(1.0 / 6.0);
    for (first, second) in [(&low, &high), (&high, &low)] {
        let system = read(&format!(
            "read rtf card\nBOND A B\nEND\nset x 1\nread para card flex append\n* title\n*\nIMPROPERS\n\nEND\n\
             read para card\nNBFIX\n{first} {second} -0.25 3.5\nEND\nreturn\n"
        ))
        .unwrap();
        let (sigma, epsilon) = lj_between(&system, 0, 3);
        assert!((rmin(sigma) - 3.5).abs() < 1e-12 && (epsilon - 0.25).abs() < 1e-12);
    }

    let original = read("").unwrap();
    let dihedrals = |system: &mol_io::CharmmSystem| {
        system
            .hamiltonian
            .terms
            .iter()
            .filter_map(|term| match term {
                PotentialTerm::DihedralPeriodic {
                    force_constant_kj_per_mol,
                    periodicity,
                    ..
                } => Some((*periodicity, force_constant_kj_per_mol / 4.184)),
                _ => None,
            })
            .collect::<Vec<_>>()
    };
    let (periodicity, _) = dihedrals(&original)[0];
    let quartet = types.join(" ").to_lowercase();
    let replaced = read(&format!(
        "DIHEDRALS\n{quartet} 7.5 {periodicity} 0.0\nEND\n"
    ))
    .unwrap();
    let values = dihedrals(&replaced);
    assert_eq!(values.len(), dihedrals(&original).len());
    assert!((values[0].1 - 7.5).abs() < 1e-12);
}

#[test]
fn shortened_psf_sections_are_rejected() {
    let text = std::fs::read_to_string(salt_bridge("psf")).unwrap();
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("short.psf");
    for section in [
        "!NATOM", "!NBOND", "!NTHETA", "!NPHI", "!NIMPHI", "!NCRTERM",
    ] {
        let mut lines = text.lines().collect::<Vec<_>>();
        let header = lines
            .iter()
            .position(|line| line.contains(section))
            .unwrap();
        lines.remove(header + 1);
        std::fs::write(&path, lines.join("\n")).unwrap();
        let result = CharmmSystemReader::read_paths(
            &path,
            salt_bridge("crd"),
            &[salt_bridge("prm")],
            CharmmReadOptions::default(),
        );
        assert!(result.is_err(), "{section}");
    }
}

#[test]
fn an_absurd_atom_count_is_an_error_and_not_an_allocation() {
    let temp = tempfile::tempdir().unwrap();
    let path = temp.path().join("huge.crd");
    for count in [u64::MAX, 4_294_967_295] {
        std::fs::write(&path, format!("* TITLE\n*\n{count} EXT\n")).unwrap();
        assert!(CharmmCrdReader::read_path(&path, None, 1024).is_err());
    }
}
