//! SMIRNOFF assignment. Labels and energies of the fixture molecules come from
//! the OpenFF toolkit, OpenFF Interchange, and OpenMM.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::collections::BTreeMap;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use mol_forcefield::{Assignment, EnvironmentOptions, Pattern, SmirnoffForceField, TermKind};
use mol_io::{MoleculeReader, MoleculeRecord, SdfReader, SmirnoffReadOptions, SmirnoffReader};
use mol_model::{DihedralKind, PotentialTerm};
use serde_json::Value;

/// Rule of the constrained release that the unconstrained one leaves out.
const HYDROGEN_CONSTRAINT: &str = "c1";
/// In kJ/mol. The programs convert units in different orders, which changed no
/// energy by more than 6e-10.
const ENERGY_TOLERANCE: f64 = 1.0e-6;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/smirnoff")
        .join(name)
}

fn openff() -> SmirnoffForceField {
    read(&[fixture("openff-2.2.1.offxml")]).unwrap()
}

fn read(paths: &[PathBuf]) -> mol_core::MolResult<SmirnoffForceField> {
    SmirnoffReader::read_paths(paths, &SmirnoffReadOptions::default())
}

fn molecules() -> Vec<(MoleculeRecord, Value)> {
    let file = std::fs::File::open(fixture("molecules.sdf")).unwrap();
    let mut reader = SdfReader::new(BufReader::new(file));
    let text = std::fs::read_to_string(fixture("reference.json")).unwrap();
    let references = serde_json::from_str::<Vec<Value>>(&text).unwrap();
    let records = std::iter::from_fn(|| reader.read_record().unwrap()).collect::<Vec<_>>();
    assert_eq!(records.len(), references.len());
    records.into_iter().zip(references).collect()
}

fn charges(record: &MoleculeRecord) -> Option<Vec<f64>> {
    record
        .data
        .iter()
        .find(|item| item.name == "atom.dprop.PartialCharge")
        .map(|item| {
            item.value
                .split_whitespace()
                .map(|value| value.parse().unwrap())
                .collect()
        })
}

fn assign(force_field: &SmirnoffForceField, record: &MoleculeRecord) -> Assignment {
    let charges = charges(record);
    let options = EnvironmentOptions {
        charges_e: charges.as_deref(),
        allow_missing: false,
    };
    force_field.assign(&record.structure, &options).unwrap()
}

type Labels = BTreeMap<Vec<usize>, String>;

fn expected_labels(reference: &Value, kind: &str) -> Labels {
    reference["labels"][kind]
        .as_array()
        .unwrap()
        .iter()
        .map(|entry| {
            let atoms = entry[0]
                .as_array()
                .unwrap()
                .iter()
                .map(|atom| usize::try_from(atom.as_u64().unwrap()).unwrap())
                .collect();
            (atoms, entry[1].as_str().unwrap().to_owned())
        })
        .collect()
}

/// Rule names per kind of term, under the atom order the toolkit uses.
fn found_labels(assignment: &Assignment) -> BTreeMap<&'static str, Labels> {
    let mut labels = BTreeMap::<_, Labels>::new();
    let mut add = |kind, atoms: Vec<usize>, source: &str| {
        let id = source.rsplit(' ').next().unwrap().to_owned();
        labels.entry(kind).or_default().insert(atoms, id);
    };
    for term in &assignment.hamiltonian.terms {
        let atoms = term.atoms().iter().map(|atom| atom.index()).collect();
        match term {
            PotentialTerm::BondHarmonic { source, .. } => add("Bonds", atoms, source),
            PotentialTerm::AngleHarmonic { source, .. } => add("Angles", atoms, source),
            PotentialTerm::DihedralPeriodic {
                kind: DihedralKind::Proper,
                source,
                ..
            } => add("ProperTorsions", atoms, source),
            PotentialTerm::DihedralPeriodic { source, .. } => {
                let mut outer = atoms[1..].to_vec();
                outer.sort_unstable();
                add(
                    "ImproperTorsions",
                    vec![outer[0], atoms[0], outer[1], outer[2]],
                    source,
                );
            }
            _ => {}
        }
    }
    for atom in &assignment.report.atoms {
        add("vdW", vec![atom.index], &atom.atom_type);
    }
    labels
}

fn energies(assignment: &Assignment, record: &MoleculeRecord) -> BTreeMap<&'static str, f64> {
    let kind = |term: &PotentialTerm| match term {
        PotentialTerm::BondHarmonic { .. } => "HarmonicBondForce",
        PotentialTerm::AngleHarmonic { .. } => "HarmonicAngleForce",
        PotentialTerm::DihedralPeriodic { .. } => "PeriodicTorsionForce",
        _ => "NonbondedForce",
    };
    [
        "HarmonicBondForce",
        "HarmonicAngleForce",
        "PeriodicTorsionForce",
        "NonbondedForce",
    ]
    .into_iter()
    .map(|name| {
        let mut part = assignment.hamiltonian.clone();
        part.terms.retain(|term| kind(term) == name);
        if name != "NonbondedForce" {
            part.pairwise = None;
        }
        let energy = part
            .evaluate_reference(record.frame.positions())
            .unwrap()
            .energy_kj_per_mol;
        (name, energy)
    })
    .collect()
}

fn check_energies(assignment: &Assignment, record: &MoleculeRecord, expected: &Value) {
    for (force, energy) in energies(assignment, record) {
        let expected = expected[force].as_f64().unwrap();
        assert!(
            (energy - expected).abs() <= ENERGY_TOLERANCE,
            "{} {force}: {energy} instead of {expected}",
            record.name
        );
    }
    let expected = expected["constraints"].as_array().unwrap();
    let constraints = &assignment.topology.constraints;
    assert_eq!(constraints.len(), expected.len(), "{}", record.name);
    for (constraint, expected) in constraints.iter().zip(expected) {
        for (atom, expected) in constraint.atoms.iter().zip(expected.as_array().unwrap()) {
            assert_eq!(atom.index() as u64, expected.as_u64().unwrap());
        }
        let distance = constraint.distance.as_nm() - expected[2].as_f64().unwrap();
        assert!(distance.abs() <= 1.0e-12, "{}: {distance}", record.name);
    }
}

fn aromatic_atoms(reference: &Value) -> Vec<Vec<usize>> {
    reference["aromatic"]
        .as_array()
        .unwrap()
        .iter()
        .map(|atom| vec![usize::try_from(atom.as_u64().unwrap()).unwrap()])
        .collect()
}

const LABELED: [&str; 5] = [
    "Bonds",
    "Angles",
    "ProperTorsions",
    "ImproperTorsions",
    "vdW",
];

/// Compares any number of molecules with `label_many.py` of
/// `experiments/2026-12-28_smirnoff`, whose output directory is `SMIRNOFF_LABELS`.
#[test]
#[ignore = "needs a directory with reference labels"]
fn rules_agree_with_openff_for_a_molecule_library() {
    let directory = PathBuf::from(std::env::var("SMIRNOFF_LABELS").unwrap());
    let file = std::fs::File::open(directory.join("molecules.sdf")).unwrap();
    let mut reader = SdfReader::new(BufReader::new(file));
    let mut force_field = openff();
    force_field
        .constraints
        .retain(|rule| rule.id != HYDROGEN_CONSTRAINT);
    let aromatic = Pattern::parse("[a:1]").unwrap();
    let text = std::fs::read_to_string(directory.join("reference.jsonl")).unwrap();
    let mut differences = Vec::new();
    let mut compared = 0;
    let mut refused = 0;
    for line in text.lines() {
        let reference = serde_json::from_str::<Value>(line).unwrap();
        let record = reader.read_record().unwrap().unwrap();
        match aromatic.find(&record.structure) {
            Ok(atoms) if atoms == aromatic_atoms(&reference) => {}
            Ok(_) => differences.push(format!("{} aromatic", record.name)),
            // Dative bonds have no order.
            Err(_) if record.bonds.iter().any(|bond| bond.source_type.is_some()) => {
                refused += 1;
                continue;
            }
            Err(error) => differences.push(format!("{}: {error}", record.name)),
        }
        let charges = vec![0.0; record.structure.atoms.len()];
        let options = EnvironmentOptions {
            charges_e: Some(&charges),
            allow_missing: true,
        };
        let covered = expected_labels(&reference, "vdW").len() == charges.len();
        let assignment = match force_field.assign(&record.structure, &options) {
            Ok(assignment) if covered => assignment,
            Err(_) if !covered => {
                refused += 1;
                continue;
            }
            Ok(_) => {
                differences.push(format!("{} should have no parameters", record.name));
                continue;
            }
            Err(error) => {
                differences.push(format!("{}: {error}", record.name));
                continue;
            }
        };
        compared += 1;
        let mut labels = found_labels(&assignment);
        for kind in LABELED {
            let found = labels.remove(kind).unwrap_or_default();
            let expected = expected_labels(&reference, kind);
            if found != expected {
                let atoms = expected
                    .iter()
                    .find(|(atoms, id)| found.get(*atoms) != Some(id));
                differences.push(format!("{} {kind} {atoms:?}", record.name));
            }
        }
    }
    println!("{compared} compared, {refused} without parameters in both");
    assert!(
        differences.is_empty(),
        "{} differences\n{}",
        differences.len(),
        differences.join("\n")
    );
}

#[test]
fn every_rule_and_energy_agrees_with_openff() {
    let constrained = openff();
    let mut flexible = constrained.clone();
    flexible
        .constraints
        .retain(|rule| rule.id != HYDROGEN_CONSTRAINT);
    let aromatic = Pattern::parse("[a:1]").unwrap();
    for (record, reference) in molecules() {
        assert_eq!(
            aromatic.find(&record.structure).unwrap(),
            aromatic_atoms(&reference),
            "{}",
            record.name
        );
        let assignment = assign(&flexible, &record);
        let mut labels = found_labels(&assignment);
        for kind in LABELED {
            let mut expected = expected_labels(&reference, kind);
            if record.name == "O" {
                // The distances of rigid water are constrained in both releases.
                expected.retain(|_, _| kind == "vdW");
            }
            assert_eq!(
                labels.remove(kind).unwrap_or_default(),
                expected,
                "{} {kind}",
                record.name
            );
        }
        for (atom, charge) in assignment
            .report
            .atoms
            .iter()
            .zip(reference["charges"].as_array().unwrap())
        {
            assert_eq!(atom.charge_e, charge.as_f64().unwrap(), "{}", record.name);
        }
        let energies = &reference["energies"];
        check_energies(
            &assignment,
            &record,
            &energies["openff_unconstrained-2.2.1"],
        );

        let assignment = assign(&constrained, &record);
        check_energies(&assignment, &record, &energies["openff-2.2.1"]);
        let pairs = assignment
            .topology
            .constraints
            .iter()
            .map(|constraint| constraint.atoms.map(mol_core::AtomId::index).to_vec())
            .collect::<Vec<_>>();
        let expected = expected_labels(&reference, "Constraints");
        assert_eq!(pairs, expected.into_keys().collect::<Vec<_>>());
    }
}

fn record(name: &str) -> MoleculeRecord {
    molecules()
        .into_iter()
        .find(|(record, _)| record.name == name)
        .unwrap()
        .0
}

/// Atoms of paracetamol that RDKit finds at tag 1 with the MDL aromaticity model.
const SMARTS_ANSWERS: &[(&str, &[usize])] = &[
    ("[#6X4:1]", &[0]),
    ("[#6X3:1]", &[1, 4, 5, 6, 7, 9, 10]),
    ("[C:1]", &[0, 1]),
    ("[c:1]", &[4, 5, 6, 7, 9, 10]),
    ("[#7:1]", &[3]),
    ("[N;H1:1]", &[3]),
    ("[!#1;!#6:1]", &[2, 3, 8]),
    ("[#6,#7;X3:1]", &[1, 3, 4, 5, 6, 7, 9, 10]),
    ("[#6,#7&X4:1]", &[0, 1, 4, 5, 6, 7, 9, 10]),
    ("[#6!X3:1]", &[0]),
    ("[*;r6:1]", &[4, 5, 6, 7, 9, 10]),
    ("[*;r5:1]", &[]),
    ("[r:1]", &[4, 5, 6, 7, 9, 10]),
    ("[x2:1]", &[4, 5, 6, 7, 9, 10]),
    ("[!x0;!#1:1]", &[4, 5, 6, 7, 9, 10]),
    ("[R0;!#1:1]", &[0, 1, 2, 3, 8]),
    ("[X1;!#1:1]", &[2]),
    ("[D3:1]", &[1, 3, 4, 5, 6, 7, 9, 10]),
    ("[H3:1]", &[0]),
    ("[H:1]", &[11, 12, 13, 14, 15, 16, 17, 18, 19]),
    ("[H]-[#8:1]", &[8]),
    ("[v2:1]", &[2, 8]),
    ("[v4X3:1]", &[1, 4, 5, 6, 7, 9, 10]),
    ("[+0;#8:1]", &[2, 8]),
    ("[-:1]", &[]),
    ("[A;!#1:1]", &[0, 1, 2, 3, 8]),
    ("[a:1]", &[4, 5, 6, 7, 9, 10]),
    ("[$([#1]-[#8]):1]", &[17]),
    ("[$([#6]=[#8]);X3:1]", &[1]),
    ("[!$([#1]-[#6]);#1:1]", &[14, 17]),
    ("[#6:1]=[#8]", &[1]),
    ("[#6:1]:[#6]-[#8]", &[6, 9]),
    ("[#6:1]@[#6]-[#8]", &[6, 9]),
    ("[#6:1]!@[#7]", &[1, 4]),
    ("[#6:1]!:;!=[#6]", &[0, 1]),
    ("[#6:1]-,:[#8]", &[7]),
    ("[#1:1]~*~*~[#8]", &[11, 12, 13, 14, 16, 18]),
    ("[#6r6:1]1~[#6]~[#6]~[#6](~[#8])~[#6]~[#6]~1", &[4]),
    ("[#6:1]%10~[#6]~[#6]~[#6](~[#7])~[#6]~[#6]~%10", &[7]),
    ("C(=O)([C:1])N", &[0]),
    ("O=C([#6:1])[NX3]", &[0]),
    ("[O:1]c", &[8]),
    ("[Cl,Br,O:1]", &[2, 8]),
    ("[OX2H:1]", &[8]),
    ("[#1:1]-[#6X3]~[#6X3]~[#6X3]-[#8]", &[15, 19]),
];

#[test]
fn smarts_follow_the_standard_precedence() {
    let paracetamol = record("CC(=O)Nc1ccc(O)cc1").structure;
    for (smarts, expected) in SMARTS_ANSWERS {
        let found = Pattern::parse(smarts)
            .unwrap()
            .find(&paracetamol)
            .unwrap()
            .concat();
        assert_eq!(found, *expected, "{smarts}");
    }
}

#[test]
fn unsupported_smarts_are_refused() {
    for (smarts, reason) in [
        ("[C@H:1]", "chirality"),
        ("C/C=C/[C:1]", "bond directions"),
        ("[R2:1]", "ring counts"),
        ("[13C:1]", "no tests"),
        ("[C^2:1]", "unknown atom test"),
        ("[C:1].[C:2]", "an atom is expected"),
        ("[C:1](", "incomplete"),
        ("[C:1]1CC", "incomplete"),
        ("[C:2]", "tags must count"),
        ("[C:1][C:1]", "tags must count"),
        ("[C,:1]", "a test is missing"),
        ("[$([#6:1]", "inner pattern does not end"),
        ("", "incomplete"),
        ("é", "an atom is expected"),
        ("[é:1]", "no tests"),
        ("C%é", "two digits"),
    ] {
        let error = Pattern::parse(smarts).unwrap_err().to_string();
        assert!(error.contains(reason), "{smarts}: {error}");
    }
}

#[test]
fn structures_without_complete_chemistry_are_refused() {
    let force_field = openff();
    let full = record("CCO");
    let refuse = |structure: &mol_core::Structure, charges: Option<&[f64]>| {
        let options = EnvironmentOptions {
            charges_e: charges,
            allow_missing: true,
        };
        force_field
            .assign(structure, &options)
            .unwrap_err()
            .to_string()
    };
    let charges = charges(&full).unwrap();
    let error = refuse(&full.structure, None);
    assert!(
        error.contains("AM1-BCC charges, which must come"),
        "{error}"
    );
    let error = refuse(&full.structure, Some(&charges[1..]));
    assert!(error.contains("one for every atom"), "{error}");

    let mut changed = full.structure.clone();
    changed.bonds[0].order = mol_core::BondOrder::Aromatic;
    let error = refuse(&changed, Some(&charges));
    assert!(error.contains("written as aromatic"), "{error}");

    let mut changed = full.structure.clone();
    changed.atoms[2].formal_charge = None;
    let error = refuse(&changed, Some(&charges));
    assert!(error.contains("no formal charge"), "{error}");

    let mut changed = full.structure.clone();
    changed.bonds.pop();
    let error = refuse(&changed, Some(&charges));
    assert!(error.contains("every hydrogen"), "{error}");
}

#[test]
fn given_charges_replace_library_charges() {
    let water = record("O");
    let given = [-0.8, 0.4, 0.4];
    let options = EnvironmentOptions {
        charges_e: Some(&given),
        allow_missing: false,
    };
    let assignment = openff().assign(&water.structure, &options).unwrap();
    assert_eq!(assignment.hamiltonian.pairwise.unwrap().charges_e, given);
}

#[test]
fn a_wrong_total_charge_is_reported() {
    let molecule = record("CCO");
    let mut charges = charges(&molecule).unwrap();
    let mut warnings = |shift: f64| {
        charges[0] += shift;
        let options = EnvironmentOptions {
            charges_e: Some(&charges),
            allow_missing: false,
        };
        openff()
            .assign(&molecule.structure, &options)
            .unwrap()
            .report
            .warnings
            .iter()
            .filter(|warning| warning.contains("add up to"))
            .count()
    };
    assert_eq!(warnings(0.0), 0);
    assert_eq!(warnings(0.5), 1);
}

fn read_text(files: &[&str]) -> mol_core::MolResult<SmirnoffForceField> {
    let directory = tempfile::tempdir().unwrap();
    let paths = files
        .iter()
        .enumerate()
        .map(|(index, text)| {
            let path = directory.path().join(format!("{index}.offxml"));
            let text = format!(
                "<SMIRNOFF version=\"0.3\" aromaticity_model=\"OEAroModel_MDL\">{text}</SMIRNOFF>"
            );
            std::fs::write(&path, text).unwrap();
            path
        })
        .collect::<Vec<_>>();
    read(&paths)
}

const NONBONDED: &str = r##"
<vdW potential="Lennard-Jones-12-6" combining_rules="Lorentz-Berthelot" scale14="0.5">
 <Atom smirks="[*:1]" epsilon="1 * kilocalorie_per_mole" rmin_half="1 * angstrom" id="any"/></vdW>
<Electrostatics scale14="0.8333333333"/>"##;

#[test]
fn later_files_take_precedence_and_must_agree_on_scales() {
    let bonds = |id: &str| {
        format!(
            r##"<Bonds potential="harmonic"><Bond smirks="[*:1]~[*:2]" length="1 * angstrom" k="2 * kilojoule_per_mole * nanometer**-2" id="{id}"/></Bonds>"##
        )
    };
    let first = format!("{NONBONDED}{}", bonds("early"));
    let second = r#"<Electrostatics scale14="0.833333"/>"#.to_owned() + &bonds("late");
    let force_field = read_text(&[&first, &second]).unwrap();
    assert_eq!(force_field.charge_scale_14, 0.833_333_333_3);
    let radius = 2_f64.powf(-1.0 / 6.0) * 0.2;
    assert!((force_field.lj[0].parameters.sigma_nm - radius).abs() < 1.0e-15);
    let molecule = record("CCO");
    let charges = charges(&molecule).unwrap();
    let options = EnvironmentOptions {
        charges_e: Some(&charges),
        allow_missing: true,
    };
    let assignment = force_field.assign(&molecule.structure, &options).unwrap();
    assert!(found_labels(&assignment)["Bonds"]
        .values()
        .all(|id| id == "late"));
    // Without permission the missing angles stop the assignment.
    let angles = assignment
        .report
        .missing
        .iter()
        .filter(|entry| entry.kind == TermKind::Angle)
        .map(|entry| entry.occurrences);
    assert_eq!(angles.sum::<usize>(), 13);
    let error = force_field
        .assign(
            &molecule.structure,
            &EnvironmentOptions {
                allow_missing: false,
                ..options
            },
        )
        .unwrap_err()
        .to_string();
    assert!(error.contains("no bond or angle parameters"), "{error}");

    let error = read_text(&[&first, r#"<Electrostatics scale14="0.5"/>"#])
        .unwrap_err()
        .to_string();
    assert!(error.contains("differs from 0.8333333333"), "{error}");
}

#[test]
fn unsupported_force_fields_are_refused() {
    let torsion = |attributes: &str| {
        format!(
            r##"<ProperTorsions potential="k*(1+cos(periodicity*theta-phase))" default_idivf="auto"><Proper smirks="[*:1]~[*:2]~[*:3]~[*:4]" periodicity1="2" phase1="0 * degree" {attributes}/></ProperTorsions>"##
        )
    };
    for (text, reason) in [
        ("<GBSA/>".to_owned(), "the section <GBSA>"),
        (
            "<ChargeIncrementModel/>".to_owned(),
            "the section <ChargeIncrementModel>",
        ),
        (
            torsion(r#"idivf1="1" k1_bondorder1="1 * kilojoule_per_mole""#),
            "fractional bond orders",
        ),
        (torsion(r#"k1="1 * kilojoule_per_mole""#), "no idivf1"),
        (torsion(r#"idivf1="1" k1="1 * kilojoule""#), "wrong unit"),
        (torsion(r#"idivf1="1""#), "no k1"),
        (
            r#"<Bonds potential="morse"/>"#.to_owned(),
            r#"potential="morse""#,
        ),
        (
            r#"<Electrostatics scale13="0.5" scale14="1"/>"#.to_owned(),
            r#"scale13="0.5""#,
        ),
        (
            r##"<Constraints><Constraint smirks="[#1:1]-[C@:2]"/></Constraints>"##.to_owned(),
            "chirality",
        ),
    ] {
        let error = read_text(&[&format!("{NONBONDED}{text}")])
            .unwrap_err()
            .to_string();
        assert!(error.contains(reason), "{text}: {error}");
        assert!(error.contains("0.offxml:"), "{error}");
    }
    let error = read_text(&[""]).unwrap_err().to_string();
    assert!(error.contains("no <vdW> section"), "{error}");
}

#[derive(serde::Deserialize)]
struct SiteReference {
    smiles: String,
    files: Vec<String>,
    energy_kj_per_mol: f64,
    forces: Vec<f64>,
    sites: Vec<[f64; 3]>,
    charges: Vec<f64>,
    exceptions: Vec<(usize, usize, f64)>,
}

fn molecules_with_sites() -> Vec<(MoleculeRecord, SiteReference)> {
    let file = std::fs::File::open(fixture("virtual-sites.sdf")).unwrap();
    let mut reader = SdfReader::new(BufReader::new(file));
    let text = std::fs::read_to_string(fixture("virtual-sites.json")).unwrap();
    serde_json::from_str::<Vec<SiteReference>>(&text)
        .unwrap()
        .into_iter()
        .map(|reference| (reader.read_record().unwrap().unwrap(), reference))
        .collect()
}

#[test]
fn virtual_sites_agree_with_openff_interchange() {
    let mut kinds = std::collections::BTreeSet::new();
    for (record, reference) in molecules_with_sites() {
        let name = &reference.smiles;
        let files = reference.files.iter().map(|file| fixture(file));
        let force_field = read(&files.collect::<Vec<_>>()).unwrap();
        let assignment = assign(&force_field, &record);
        let atoms = record.structure.atoms.len();
        let topology = &assignment.topology;
        let total = assignment.structure.atoms.len();
        assert_eq!(
            topology.virtual_sites.len(),
            reference.sites.len(),
            "{name}"
        );
        assert_eq!(total, atoms + reference.sites.len());
        kinds.extend(topology.virtual_sites.iter().map(|site| site.parents.len()));

        let mut positions = record.frame.positions().to_vec();
        positions.resize(total * 3, 0.0);
        topology.reconstruct_virtual_sites(&mut positions).unwrap();
        // The toolkit numbers sites in another order; the place tells which is which.
        let site_of = |own: usize| {
            (0..reference.sites.len())
                .find(|index| {
                    (0..3).all(|axis| {
                        (reference.sites[*index][axis] - positions[own * 3 + axis]).abs() < 1.0e-9
                    })
                })
                .unwrap_or_else(|| panic!("{name}: no reference site at particle {own}"))
        };
        let index = (0..total)
            .map(|own| {
                if own < atoms {
                    own
                } else {
                    atoms + site_of(own)
                }
            })
            .collect::<Vec<_>>();

        let pairwise = assignment.hamiltonian.pairwise.as_ref().unwrap();
        for (own, charge) in pairwise.charges_e.iter().enumerate() {
            assert!(
                (charge - reference.charges[index[own]]).abs() < 1.0e-12,
                "{name}"
            );
            assert!((charge - assignment.report.atoms[own].charge_e).abs() < 1.0e-12);
        }
        let mut pairs = topology
            .exclusions
            .iter()
            .map(|pair| (pair.first, pair.second))
            .chain(
                topology
                    .exceptions
                    .iter()
                    .map(|pair| (pair.first, pair.second)),
            )
            .map(|(first, second)| {
                let pair = [index[first.index()], index[second.index()]];
                (pair[0].min(pair[1]), pair[0].max(pair[1]))
            })
            .collect::<Vec<_>>();
        pairs.sort_unstable();
        let expected = reference
            .exceptions
            .iter()
            .map(|(first, second, _)| (*first, *second))
            .collect::<Vec<_>>();
        assert_eq!(pairs, expected, "{name}");

        let mut result = assignment
            .hamiltonian
            .evaluate_reference(&positions)
            .unwrap();
        assert!(
            (result.energy_kj_per_mol - reference.energy_kj_per_mol).abs() < ENERGY_TOLERANCE,
            "{name}: {} {}",
            result.energy_kj_per_mol,
            reference.energy_kj_per_mol
        );
        topology
            .propagate_virtual_site_forces(&positions, &mut result.forces_kj_per_mol_nm)
            .unwrap();
        for (actual, expected) in result.forces_kj_per_mol_nm[..atoms * 3]
            .iter()
            .zip(&reference.forces)
        {
            assert!(
                (actual - expected).abs() < 1.0e-5,
                "{name}: {actual} {expected}"
            );
        }
    }
    assert_eq!(kinds.into_iter().collect::<Vec<_>>(), [2, 3, 4]);
}

#[test]
fn virtual_site_sections_are_checked() {
    let text = std::fs::read_to_string(fixture("virtual-sites.offxml")).unwrap();
    let start = text.find("<VirtualSites").unwrap();
    let text = &text[start..text.find("</SMIRNOFF>").unwrap()];
    assert_eq!(read_text(&[NONBONDED, text]).unwrap().sites.len(), 6);
    for (from, to) in [
        ("exclusion_policy=\"parents\"", "exclusion_policy=\"all\""),
        ("type=\"BondCharge\"", "type=\"Halo\""),
        ("match=\"once\"", "match=\"twice\""),
        ("charge_increment2=", "charge_increment9="),
        ("inPlaneAngle=\"120.0 * degree\"", "inPlaneAngle=\"None\""),
    ] {
        assert!(text.contains(from));
        assert!(
            read_text(&[NONBONDED, &text.replacen(from, to, 1)]).is_err(),
            "{to}"
        );
    }
}
