//! SDF and MOL2 records, compared with values from RDKit and antechamber.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::io::Cursor;
use std::path::Path;

use mol_core::BondOrder;
use mol_io::{
    BondStereo, Mol2Reader, Mol2Writer, MoleculeFormat, MoleculeReader, MoleculeRecord,
    MoleculeWriteOptions, MoleculeWriter, Radical, SdfReader, SdfWriter,
};

fn fixture(name: &str) -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/fixtures/chem")
            .join(name),
    )
    .unwrap()
}

fn read_all(format: MoleculeFormat, text: &str) -> mol_core::MolResult<Vec<MoleculeRecord>> {
    let input = Cursor::new(text.to_owned());
    let mut reader: Box<dyn MoleculeReader> = match format {
        MoleculeFormat::Sdf => Box::new(SdfReader::new(input)),
        MoleculeFormat::Mol2 => Box::new(Mol2Reader::new(input)),
    };
    let mut records = Vec::new();
    while let Some(record) = reader.read_record()? {
        records.push(record);
    }
    Ok(records)
}

fn sdf(text: &str) -> mol_core::MolResult<Vec<MoleculeRecord>> {
    read_all(MoleculeFormat::Sdf, text)
}

fn mol2(text: &str) -> mol_core::MolResult<Vec<MoleculeRecord>> {
    read_all(MoleculeFormat::Mol2, text)
}

fn write(
    format: MoleculeFormat,
    records: &[MoleculeRecord],
    drop_unrepresentable: bool,
) -> mol_core::MolResult<String> {
    let options = MoleculeWriteOptions {
        drop_unrepresentable,
    };
    let mut output = Vec::new();
    {
        let mut writer: Box<dyn MoleculeWriter + '_> = match format {
            MoleculeFormat::Sdf => Box::new(SdfWriter::new(&mut output, options)),
            MoleculeFormat::Mol2 => Box::new(Mol2Writer::new(&mut output, options)),
        };
        for record in records {
            writer.write_record(record)?;
        }
        writer.finish()?;
    }
    Ok(String::from_utf8(output).unwrap())
}

fn error<T: std::fmt::Debug>(result: mol_core::MolResult<T>) -> String {
    match result.unwrap_err() {
        mol_core::MolError::Diagnostic { diagnostic } => {
            format!("line {}: {}", diagnostic.line.unwrap(), diagnostic.message)
        }
        other => other.to_string(),
    }
}

#[test]
fn both_sdf_versions_match_rdkit() {
    let reference: serde_json::Value = serde_json::from_str(&fixture("molecules.json")).unwrap();
    let molecules = reference["molecules"].as_array().unwrap();
    for name in ["molecules.sdf", "molecules-v3000.sdf"] {
        let records = sdf(&fixture(name)).unwrap();
        assert_eq!(records.len(), molecules.len());
        for (record, expected) in records.iter().zip(molecules) {
            assert_eq!(record.name, expected["name"].as_str().unwrap());
            assert!(record.warnings.is_empty(), "{:?}", record.warnings);
            let atoms = expected["atoms"].as_array().unwrap();
            assert_eq!(record.structure.atoms.len(), atoms.len());
            for (index, expected) in atoms.iter().enumerate() {
                let atom = &record.structure.atoms[index];
                let chemistry = &record.atoms[index];
                assert_eq!(atom.element.as_deref(), expected["element"].as_str());
                assert_eq!(atom.formal_charge, expected["charge"].as_f64());
                let isotope = expected["isotope"].as_u64().filter(|mass| *mass != 0);
                assert_eq!(chemistry.isotope.map(u64::from), isotope);
                let radical = (expected["radical"] == 1).then_some(Radical::Doublet);
                assert_eq!(chemistry.radical, radical);
                for axis in 0..3 {
                    let position = record.frame.positions()[3 * index + axis] * 10.0;
                    let expected = expected["xyz"][axis].as_f64().unwrap();
                    assert!((position - expected).abs() < 1.1e-4);
                }
            }
            let bonds = record
                .structure
                .bonds
                .iter()
                .map(|bond| {
                    let order = match bond.order {
                        BondOrder::Single => "SINGLE",
                        BondOrder::Double => "DOUBLE",
                        BondOrder::Triple => "TRIPLE",
                        BondOrder::Aromatic => "AROMATIC",
                        BondOrder::Unknown => "UNKNOWN",
                    };
                    serde_json::json!([bond.first.index(), bond.second.index(), order])
                })
                .collect::<Vec<_>>();
            assert_eq!(serde_json::Value::Array(bonds), expected["bonds"]);
            let data = record
                .data
                .iter()
                .map(|item| (item.name.clone(), item.value.clone().into()))
                .collect::<serde_json::Map<_, _>>();
            assert_eq!(serde_json::Value::Object(data), expected["props"]);
        }
    }
}

#[test]
fn records_survive_a_round_trip_in_their_own_format() {
    for (format, name) in [
        (MoleculeFormat::Sdf, "molecules.sdf"),
        (MoleculeFormat::Mol2, "alanine-sybyl.mol2"),
        (MoleculeFormat::Mol2, "nitrobenzene-gaff2.mol2"),
    ] {
        let records = read_all(format, &fixture(name)).unwrap();
        let text = write(format, &records, false).unwrap();
        assert_eq!(read_all(format, &text).unwrap(), records, "{name}");
    }
}

#[test]
fn antechamber_types_give_elements_and_charges() {
    let sybyl = &mol2(&fixture("alanine-sybyl.mol2")).unwrap()[0];
    let elements = |record: &MoleculeRecord| {
        record
            .structure
            .atoms
            .iter()
            .map(|atom| atom.element.clone().unwrap())
            .collect::<String>()
    };
    assert_eq!(elements(sybyl), "CCNCOOHHHHHHH");
    assert_eq!(sybyl.atoms[4].atom_type.as_deref(), Some("O.co2"));
    let total = sybyl
        .atoms
        .iter()
        .map(|atom| atom.partial_charge_e.unwrap())
        .sum::<f64>();
    assert!(total.abs() < 1.0e-5, "{total}");
    // MOL2 has no formal charges; zero would be a wrong statement here.
    assert!(sybyl
        .structure
        .atoms
        .iter()
        .all(|atom| atom.formal_charge.is_none()));
    assert_eq!(sybyl.structure.residues[0].name, "MOL");

    let gaff = &mol2(&fixture("nitrobenzene-gaff2.mol2")).unwrap()[0];
    assert_eq!(elements(gaff), "CCCCCCNOOHHHHH");
    assert_eq!(gaff.atoms[0].atom_type.as_deref(), Some("ca"));
    assert!(gaff.warnings.is_empty());
}

/// Two atoms and one bond, with replaceable atom lines and properties.
fn v2000(first: &str, second: &str, bond: &str, properties: &str) -> String {
    format!(
        "name\n  program\ncomment\n  2  1  0  0  1  0  0  0  0  0999 V2000\n\
         \u{20}   1.0000    2.0000    3.0000 {first}\n    0.0000    0.0000    0.0000 {second}\n\
         {bond}\n{properties}M  END\n$$$$\n"
    )
}

const PLAIN: &str = "C   0  0  0  0  0  0  0  0  0  0  0  0";

#[test]
fn atom_block_codes_are_decoded_and_replaced_by_property_lines() {
    let first = "C  -1  3  2  0  0 15  0  0  0  7  0  0";
    let second = "O   0  4  0  0  0  0  0  0  0  0  0  0";
    let record = &sdf(&v2000(first, second, "  1  2  1  1", "")).unwrap()[0];
    assert_eq!((&*record.name, &*record.comment), ("name", "comment"));
    assert!(record.chiral);
    assert_eq!(record.frame.positions()[..3], [0.1, 0.2, 0.3]);
    let atom = &record.atoms[0];
    assert_eq!(record.structure.atoms[0].formal_charge, Some(1.0));
    assert_eq!(
        (atom.isotope, atom.parity, atom.valence, atom.atom_map),
        (Some(11), Some(2), Some(0), Some(7))
    );
    assert_eq!(record.atoms[1].radical, Some(Radical::Doublet));
    assert_eq!(record.bonds[0].stereo, Some(BondStereo::Up));

    // One CHG line replaces every charge and radical of the atom block.
    let properties = "M  CHG  1   2  -1\nM  ISO  1   2  18\n";
    let record = &sdf(&v2000(first, second, "  1  2  2  3", properties)).unwrap()[0];
    assert_eq!(record.structure.atoms[0].formal_charge, Some(0.0));
    assert_eq!(record.structure.atoms[1].formal_charge, Some(-1.0));
    assert_eq!(record.atoms[1].radical, None);
    assert_eq!(record.atoms[0].isotope, None);
    assert_eq!(record.atoms[1].isotope, Some(18));
    assert_eq!(record.bonds[0].stereo, Some(BondStereo::Either));

    for (code, charge) in [
        (1, 3.0),
        (2, 2.0),
        (3, 1.0),
        (5, -1.0),
        (6, -2.0),
        (7, -3.0),
    ] {
        let atom = format!("N   0{code:3}  0  0  0  0  0  0  0  0  0  0");
        let record = &sdf(&v2000(&atom, PLAIN, "  1  2  1  0", "")).unwrap()[0];
        assert_eq!(record.structure.atoms[0].formal_charge, Some(charge));
    }
    let deuterium = "D   0  0";
    let record = &sdf(&v2000(deuterium, PLAIN, "  1  2  1  0", "")).unwrap()[0];
    assert_eq!(record.structure.atoms[0].element.as_deref(), Some("H"));
    assert_eq!(record.atoms[0].isotope, Some(2));
}

#[test]
fn uninterpreted_lines_are_kept_and_written_back() {
    let properties = "A    2\nalias text\nM  STY  1   1 DAT\nM  SAL   1  1   1\n";
    let text = v2000(PLAIN, PLAIN, "  1  2  1  0", properties);
    let records = sdf(&text).unwrap();
    assert_eq!(records[0].retained.len(), 3);
    assert_eq!(records[0].warnings.len(), 3);
    let written = write(MoleculeFormat::Sdf, &records, false).unwrap();
    assert!(written.contains(properties), "{written}");
    let message = error(write(MoleculeFormat::Mol2, &records, false));
    assert!(message.contains("uninterpreted source text"), "{message}");
}

const V3000: &str = "metal
  program
comment
  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 3 2 1 0 1
M  V30 BEGIN ATOM
M  V30 7 Zn 0 0 0 0 CHG=2
M  V30 3 N 1.5 0 0 4 CHG=-1 MASS=15 CFG=1 -
M  V30 VAL=3
M  V30 9 C 2.5 0 0 0 VAL=-1 RAD=3
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 9 3 7
M  V30 2 1 3 9 CFG=3
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 DAT 0 ATOMS=(1 3) FIELDNAME=\"a b\"
M  V30 END SGROUP
M  V30 END CTAB
M  END
";

#[test]
fn v3000_properties_dative_bonds_and_groups() {
    let records = sdf(V3000).unwrap();
    let record = &records[0];
    assert_eq!(record.structure.atoms[1].formal_charge, Some(-1.0));
    let nitrogen = &record.atoms[1];
    assert_eq!(
        (
            nitrogen.isotope,
            nitrogen.parity,
            nitrogen.valence,
            nitrogen.atom_map
        ),
        (Some(15), Some(1), Some(3), Some(4))
    );
    assert_eq!(record.atoms[2].valence, Some(0));
    assert_eq!(record.atoms[2].radical, Some(Radical::Triplet));
    // Atom numbers need not count from one.
    let bond = &record.structure.bonds[0];
    assert_eq!((bond.first.index(), bond.second.index()), (1, 0));
    assert_eq!(bond.order, BondOrder::Unknown);
    assert_eq!(record.bonds[0].source_type.as_deref(), Some("9"));
    assert_eq!(record.bonds[1].stereo, Some(BondStereo::Down));

    let written = write(MoleculeFormat::Sdf, &records, false).unwrap();
    assert!(written.contains("ATOMS=(1 3) FIELDNAME=\"a b\""));
    assert_eq!(sdf(&written).unwrap(), records);
}

#[test]
fn large_and_wide_molecules_use_v3000() {
    let mut record = sdf(&v2000(PLAIN, PLAIN, "  1  2  1  0", ""))
        .unwrap()
        .remove(0);
    let write_one = |record: &MoleculeRecord| {
        write(MoleculeFormat::Sdf, std::slice::from_ref(record), false).unwrap()
    };
    assert!(write_one(&record).contains("V2000"));
    let mut positions = record.frame.positions().to_vec();
    positions[0] = -10_000.0;
    record.frame.set_positions(positions).unwrap();
    let text = write_one(&record);
    assert!(text.contains("V3000"));
    assert_eq!(sdf(&text).unwrap()[0].frame.positions()[0], -10_000.0);
}

#[test]
fn queries_and_damaged_sdf_files_are_rejected_with_their_line() {
    let atom = |symbol: &str| format!("{symbol:<3} 0  0");
    let bond = "  1  2  1  0";
    let cases = [
        (
            v2000(&atom("A"), PLAIN, bond, ""),
            "line 5: \"A\" is not an element",
        ),
        (v2000(&atom("R#"), PLAIN, bond, ""), "line 5"),
        (v2000("C   0  0  0  2", PLAIN, bond, ""), "hydrogen count"),
        (
            v2000(PLAIN, PLAIN, "  1  2  8  0", ""),
            "line 7: bond type 8",
        ),
        (
            v2000(PLAIN, PLAIN, "  1  3  1  0", ""),
            "line 7: the bond names atom 3",
        ),
        (
            v2000(PLAIN, PLAIN, bond, "M  ALS   1  2 F C   N\n"),
            "line 8: M  ALS",
        ),
        (
            v2000(PLAIN, PLAIN, bond, "M  CHG  1   3   1\n"),
            "line 8: the line names atom 3",
        ),
        (
            V3000.replace("COUNTS 3 2", "COUNTS 3 1"),
            "counts do not match",
        ),
        (V3000.replace("1 9 3 7", "1 10 3 7"), "bond type 10"),
        (V3000.replace("CFG=1", "HCOUNT=1"), "atom property HCOUNT"),
        (V3000.replace(" V3000", ""), "neither V2000 nor V3000"),
    ];
    for (text, expected) in cases {
        let message = error(sdf(&text));
        assert!(message.contains(expected), "{message}\n{expected}");
    }
    let complete = v2000(PLAIN, PLAIN, bond, "");
    let cut = &complete[..complete.find("M  END").unwrap()];
    assert!(error(sdf(cut)).contains("ends inside a molecule"));
    assert!(sdf(&format!("{complete}\n\n\n\n\n")).unwrap().len() == 1);
    assert!(sdf("").unwrap().is_empty());
}

const COMPLEX: &str = "# made by hand
@<TRIPOS>MOLECULE
complex
 5 4 3 0 1
PROTEIN
USER_CHARGES
****
two chains

@<TRIPOS>ATOM
# comment
1 N 1.0 0.0 0.0 N.4 1 ALA12 0.25
2 CA 2.0 0.0 0.0 \\
C.3 1 ALA12 -0.25
3 ZN 3.0 0.0 0.0 Zn 2 ZN1 2.0
4 X1 4.0 0.0 0.0 Du 3 LIG 0.0
5 CA 5.0 0.0 0.0 CT 3 LIG 0.0
@<TRIPOS>BOND
1 1 2 am BACKBONE
2 2 3 un
3 4 5 du
4 2 5 ar
@<TRIPOS>SUBSTRUCTURE
1 ALA12 1 RESIDUE 4 A ALA 1 ROOT
2 ZN1 3 GROUP 0 B **** 0
3 LIG 4
@<TRIPOS>UNITY_ATOM_ATTR
1 1
charge 1
3 1
charge 2
@<TRIPOS>CRYSIN
20.0 30.0 40.0 90.0 90.0 90.0 19 1
@<TRIPOS>SET
STATIC ATOMS
";

#[test]
fn mol2_residues_charges_cell_and_other_sections() {
    let records = mol2(COMPLEX).unwrap();
    let record = &records[0];
    assert_eq!((&*record.name, &*record.comment), ("complex", "two chains"));
    let structure = &record.structure;
    let residues = structure
        .residues
        .iter()
        .map(|residue| {
            let chain = residue
                .chain
                .map(|chain| &*structure.chains[chain.index()].name);
            (&*residue.name, residue.source_number, chain)
        })
        .collect::<Vec<_>>();
    assert_eq!(
        residues,
        [
            ("ALA", Some(12), Some("A")),
            ("ZN1", Some(2), Some("B")),
            ("LIG", Some(3), None)
        ]
    );
    let elements = structure
        .atoms
        .iter()
        .map(|atom| atom.element.as_deref())
        .collect::<Vec<_>>();
    // `CT` is an AMBER type, which does not follow the SYBYL or GAFF spelling.
    assert_eq!(elements, [Some("N"), Some("C"), Some("Zn"), None, None]);
    let warnings = record.warnings.join("\n");
    assert!(warnings.contains("element of CA (CT)"), "{warnings}");
    assert!(!warnings.contains("X1"), "a dummy atom has no element");
    assert!(warnings.contains("space group 19"), "{warnings}");
    assert!(warnings.contains("SET was kept"), "{warnings}");
    let charges = structure
        .atoms
        .iter()
        .map(|atom| atom.formal_charge.unwrap())
        .collect::<Vec<_>>();
    assert_eq!(charges, [1.0, 0.0, 2.0, 0.0, 0.0]);
    let orders = structure
        .bonds
        .iter()
        .zip(&record.bonds)
        .map(|(bond, chemistry)| (bond.order, chemistry.source_type.as_deref()))
        .collect::<Vec<_>>();
    assert_eq!(
        orders,
        [
            (BondOrder::Single, Some("am")),
            (BondOrder::Unknown, None),
            (BondOrder::Unknown, Some("du")),
            (BondOrder::Aromatic, None)
        ]
    );
    assert!((record.frame.cell().unwrap().vectors[2][2] - 4.0).abs() < 1.0e-12);

    let written = write(MoleculeFormat::Mol2, &records, false).unwrap();
    let mut again = mol2(&written).unwrap();
    // The writer states space group 1 because the file lists every atom.
    let mut expected = records.clone();
    expected[0]
        .warnings
        .retain(|warning| !warning.contains("space group"));
    assert_eq!(again.remove(0), expected.remove(0));
}

#[test]
fn damaged_mol2_files_are_rejected() {
    for (from, to, expected) in [
        ("4 2 5 ar", "4 2 5 nc", "bond type nc is not a bond"),
        ("4 2 5 ar", "4 2 6 ar", "has no atom 6"),
        (
            "5 4 3 0 1",
            "6 4 3 0 1",
            "states 6 atoms and 4 bonds but holds 5 and 4",
        ),
        ("5 CA 5.0", "4 CA 5.0", "atom number 4 is repeated"),
        ("3 ZN 3.0", "3 ZN x", "invalid coordinate"),
        ("charge 2", "colour 2", "atom attribute \"colour 2\""),
    ] {
        let message = error(mol2(&COMPLEX.replace(from, to)));
        assert!(message.contains(expected), "{message}");
    }
}

#[test]
fn conversions_name_what_they_would_lose() {
    let records = sdf(&fixture("molecules.sdf")).unwrap();
    let message = error(write(MoleculeFormat::Mol2, &records, false));
    for part in ["caffeine", "SYBYL atom types", "data items"] {
        assert!(message.contains(part), "{message}");
    }
    let losses = records
        .iter()
        .flat_map(|record| record.losses(MoleculeFormat::Mol2))
        .collect::<std::collections::BTreeSet<_>>();
    assert!(losses.contains("isotopes") && losses.contains("radicals"));

    // Formal charges reach MOL2 and come back.
    let text = write(MoleculeFormat::Mol2, &records, true).unwrap();
    let back = mol2(&text).unwrap();
    let charges = |record: &MoleculeRecord| {
        record
            .structure
            .atoms
            .iter()
            .map(|atom| atom.formal_charge.unwrap_or(0.0))
            .collect::<Vec<_>>()
    };
    for (before, after) in records.iter().zip(&back) {
        assert_eq!(charges(before), charges(after));
    }

    let ligand = mol2(&fixture("alanine-sybyl.mol2")).unwrap();
    let message = error(write(MoleculeFormat::Sdf, &ligand, false));
    for part in ["partial charges", "unknown formal charges", "residues"] {
        assert!(message.contains(part), "{message}");
    }
    let mut unknown = mol2(COMPLEX).unwrap();
    unknown[0].structure.atoms[3].element = Some("C".to_owned());
    unknown[0].structure.atoms[4].element = Some("C".to_owned());
    let message = error(write(MoleculeFormat::Sdf, &unknown, true));
    assert!(
        message.contains("order of the bond between atoms 2 and 3"),
        "{message}"
    );

    let mut blank = sdf(&v2000(PLAIN, PLAIN, "  1  2  1  0", "")).unwrap();
    blank[0].data.push(mol_io::DataItem {
        name: "note".to_owned(),
        value: "one\n\ntwo".to_owned(),
    });
    assert!(error(write(MoleculeFormat::Sdf, &blank, true)).contains("blank line"));
}
