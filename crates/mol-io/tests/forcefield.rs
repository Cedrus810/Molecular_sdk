//! Force-field XML and parameter assignment, checked against values worked out
//! by hand. `validate-engines` compares complete force fields with OpenMM and
//! AMBER.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::path::PathBuf;

use mol_core::{BondOrder, NewAtom, ResidueId, Structure};
use mol_forcefield::{AssignOptions, Assignment, ForceField, TermKind};
use mol_io::{OpenMMForceFieldReadOptions, OpenMMForceFieldReader};
use mol_model::{PotentialTerm, VirtualSiteGeometry};

fn read(files: &[&str]) -> mol_core::MolResult<ForceField> {
    let directory = tempfile::tempdir().unwrap();
    let paths = files
        .iter()
        .enumerate()
        .map(|(index, text)| {
            let path = directory.path().join(format!("{index}.xml"));
            std::fs::write(&path, format!("<ForceField>\n{text}\n</ForceField>")).unwrap();
            path
        })
        .collect::<Vec<PathBuf>>();
    OpenMMForceFieldReader::read_paths(&paths, OpenMMForceFieldReadOptions::default())
}

fn error(result: mol_core::MolResult<impl std::fmt::Debug>) -> String {
    result.unwrap_err().to_string()
}

/// Residues given as `(name, [(atom, element)])`; bonds by atom index.
fn structure(residues: &[(&str, &[(&str, &str)])], bonds: &[[usize; 2]]) -> Structure {
    let mut structure = Structure::new();
    let mut atoms = Vec::new();
    for (number, (name, members)) in residues.iter().enumerate() {
        let residue = structure
            .add_residue(*name, Some(number as i32 + 1), None)
            .unwrap();
        for (atom, element) in *members {
            let mut new = NewAtom::new(*atom).with_residue(residue, None);
            if !element.is_empty() {
                new = new.with_element(*element);
            }
            atoms.push(structure.add_atom(new).unwrap());
        }
    }
    for [first, second] in bonds {
        structure
            .add_bond(atoms[*first], atoms[*second], BondOrder::Single)
            .unwrap();
    }
    structure
}

fn assign(force_field: &ForceField, structure: &Structure) -> mol_core::MolResult<Assignment> {
    force_field.assign(structure, &AssignOptions::default())
}

fn torsions(assignment: &Assignment) -> Vec<([usize; 4], f64)> {
    assignment
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::DihedralPeriodic {
                atoms,
                force_constant_kj_per_mol,
                ..
            } => Some((atoms.map(|atom| atom.index()), *force_constant_kj_per_mol)),
            _ => None,
        })
        .collect()
}

/// A chain A-B-C-D of four different elements.
const CHAIN: &str = r#"
<AtomTypes>
 <Type name="a" class="A" element="C" mass="12.0"/>
 <Type name="b" class="B" element="N" mass="14.0"/>
 <Type name="c" class="C" element="O" mass="16.0"/>
 <Type name="d" class="D" element="S" mass="32.0"/>
</AtomTypes>
<Residues>
 <Residue name="CHN">
  <Atom name="A" type="a" charge="0.5"/><Atom name="B" type="b" charge="-0.25"/>
  <Atom name="C" type="c" charge="-0.5"/><Atom name="D" type="d" charge="0.25"/>
  <Bond atomName1="A" atomName2="B"/><Bond from="1" to="2"/><Bond from="2" to="3"/>
 </Residue>
</Residues>
<NonbondedForce coulomb14scale="0.5" lj14scale="0.25">
 <UseAttributeFromResidue name="charge"/>
 <Atom class="A" sigma="0.3" epsilon="0.4"/><Atom type="b" sigma="0.2" epsilon="0.1"/>
 <Atom type="c" sigma="0.2" epsilon="0.1"/><Atom type="d" sigma="0.5" epsilon="0.9"/>
</NonbondedForce>
"#;
const CHAIN_BONDS: &str = r#"
<HarmonicBondForce>
 <Bond class1="A" class2="B" length="0.11" k="100"/>
 <Bond class1="C" class2="B" length="0.12" k="200"/>
 <Bond type1="c" type2="d" length="0.13" k="300"/>
</HarmonicBondForce>
<HarmonicAngleForce>
 <Angle class1="A" class2="B" class3="C" angle="1.5" k="10"/>
 <Angle class1="" class2="C" class3="" angle="1.6" k="20"/>
</HarmonicAngleForce>
"#;

fn chain() -> Structure {
    structure(
        &[("CHN", &[("A", "C"), ("B", "N"), ("C", "O"), ("D", "S")])],
        &[[0, 1], [1, 2], [2, 3]],
    )
}

#[test]
fn assigns_types_bonded_terms_and_scaled_pairs() {
    let force_field = read(&[CHAIN, CHAIN_BONDS]).unwrap();
    let assignment = assign(&force_field, &chain()).unwrap();
    let bonds = assignment
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::BondHarmonic {
                force_constant_kj_per_mol_nm2,
                equilibrium,
                source,
                ..
            } => Some((
                equilibrium.as_nm(),
                *force_constant_kj_per_mol_nm2,
                source.rsplit('/').next().unwrap().to_owned(),
            )),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(
        bonds,
        [
            (0.11, 100.0, "1.xml:4".to_owned()),
            (0.12, 200.0, "1.xml:5".to_owned()),
            (0.13, 300.0, "1.xml:6".to_owned())
        ]
    );
    let topology = &assignment.topology;
    assert_eq!(topology.exclusions.len(), 5);
    let [pair] = topology.exceptions.as_slice() else {
        panic!("one 1-4 pair expected");
    };
    assert!((pair.charge_product_e2.unwrap() - 0.5 * 0.25 * 0.5).abs() < 1e-15);
    assert!((pair.lj_sigma.unwrap().as_nm() - 0.4).abs() < 1e-15);
    assert!((pair.lj_epsilon_kj_per_mol.unwrap() - 0.25 * 0.6).abs() < 1e-15);
    let masses = assignment
        .structure
        .atoms
        .iter()
        .map(|atom| atom.mass.unwrap().as_da())
        .collect::<Vec<_>>();
    assert_eq!(masses, [12.0, 14.0, 16.0, 32.0]);

    let report = &assignment.report;
    assert_eq!(report.terms[&TermKind::Angle], 2);
    assert!(report.conflicts.is_empty() && report.total_charge_e.abs() < 1e-15);
    assert_eq!(report.residues[0].template, "CHN");
    assert_eq!(report.atoms[3].atom_type, "d");
    // The torsion has no rule, which is reported but not an error.
    let [missing] = report.missing.as_slice() else {
        panic!("one missing entry expected");
    };
    assert_eq!(missing.kind, TermKind::ProperTorsion);
    assert_eq!(missing.atoms, [0, 1, 2, 3]);
}

#[test]
fn specific_torsions_beat_wildcards_and_equal_rules_are_reported() {
    let torsion = |types: [&str; 4], k: f64| {
        format!(
            r#"<Proper class1="{}" class2="{}" class3="{}" class4="{}" periodicity1="1" phase1="0" k1="{k}"/>"#,
            types[0], types[1], types[2], types[3]
        )
    };
    let run = |rules: &[String]| {
        let section = format!(
            "<PeriodicTorsionForce>\n{}\n</PeriodicTorsionForce>",
            rules.join("\n")
        );
        let assignment = assign(&read(&[CHAIN, CHAIN_BONDS, &section]).unwrap(), &chain()).unwrap();
        (torsions(&assignment), assignment.report.conflicts)
    };
    let wildcard = torsion(["", "B", "C", ""], 1.0);
    let other_wildcard = torsion(["", "C", "B", ""], 2.0);
    let specific = torsion(["D", "C", "B", "A"], 3.0);
    let other_specific = torsion(["A", "B", "C", "D"], 4.0);

    let (chosen, conflicts) = run(&[wildcard.clone(), specific.clone()]);
    assert_eq!(chosen, [([0, 1, 2, 3], 3.0)]);
    assert!(conflicts.is_empty(), "a wildcard does not compete");

    let (chosen, conflicts) = run(&[wildcard.clone(), other_wildcard]);
    assert_eq!(chosen, [([0, 1, 2, 3], 1.0)]);
    assert_eq!(conflicts.len(), 1);

    let (chosen, conflicts) = run(&[wildcard, specific.clone(), other_specific]);
    assert_eq!(chosen, [([0, 1, 2, 3], 3.0)]);
    let [conflict] = conflicts.as_slice() else {
        panic!("one conflict expected");
    };
    assert_eq!(conflict.atoms, [0, 1, 2, 3]);
    assert_eq!(conflict.types, ["a", "b", "c", "d"]);
    let candidates = conflict
        .candidates
        .iter()
        .map(|candidate| {
            let source = candidate.source.rsplit('/').next().unwrap();
            (source, candidate.wildcard, candidate.selected)
        })
        .collect::<Vec<_>>();
    assert_eq!(
        candidates,
        [("2.xml:4", false, true), ("2.xml:5", false, false)]
    );

    let (_, conflicts) = run(&[specific.clone(), specific]);
    assert!(conflicts.is_empty(), "equal parameters do not conflict");
}

#[test]
fn missing_bonds_and_angles_name_every_atom() {
    let force_field = read(&[
        CHAIN,
        r#"<HarmonicBondForce><Bond class1="A" class2="B" length="0.1" k="1"/></HarmonicBondForce>"#,
    ])
    .unwrap();
    let message = error(assign(&force_field, &chain()));
    for part in [
        "bond b-c between atoms 1 (B), 2 (C)",
        "bond c-d between atoms 2 (C), 3 (D)",
        "angle a-b-c between atoms 0 (A), 1 (B), 2 (C)",
    ] {
        assert!(message.contains(part), "{message}");
    }
    let assignment = force_field
        .assign(
            &chain(),
            &AssignOptions {
                allow_missing: true,
                ..AssignOptions::default()
            },
        )
        .unwrap();
    assert_eq!(assignment.report.missing.len(), 5);
    assert_eq!(assignment.report.terms[&TermKind::Bond], 1);
}

/// Center X with neighbors P and Q of one type and R of another.
const CENTER: &str = r#"
<AtomTypes>
 <Type name="x" class="X" element="N" mass="14.0"/>
 <Type name="p" class="P" element="H" mass="1.0"/>
 <Type name="r" class="R" element="C" mass="12.0"/>
</AtomTypes>
<Residues>
 <Residue name="CEN">
  <Atom name="X" type="x" charge="0"/><Atom name="R" type="r" charge="0"/>
  <Atom name="P" type="p" charge="0"/><Atom name="Q" type="p" charge="0"/>
  <Bond atomName1="X" atomName2="P"/><Bond atomName1="X" atomName2="Q"/>
  <Bond atomName1="X" atomName2="R"/>
 </Residue>
</Residues>
<HarmonicBondForce><Bond class1="X" class2="" length="0.1" k="1"/></HarmonicBondForce>
<HarmonicAngleForce><Angle class1="" class2="X" class3="" angle="2" k="1"/></HarmonicAngleForce>
<NonbondedForce coulomb14scale="1" lj14scale="1">
 <UseAttributeFromResidue name="charge"/><Atom class="" sigma="0.3" epsilon="0.4"/>
</NonbondedForce>
"#;

#[test]
fn improper_order_follows_the_template_and_not_the_file() {
    let run = |ordering: &str, rules: &str, order: [usize; 4]| {
        let section = format!(
            r#"<PeriodicTorsionForce ordering="{ordering}">{rules}</PeriodicTorsionForce>"#
        );
        let names = [("X", "N"), ("R", "C"), ("P", "H"), ("Q", "H")];
        let atoms = order.map(|index| names[index]);
        let center = order.iter().position(|index| *index == 0).unwrap();
        let bonds = (0..4)
            .filter(|atom| *atom != center)
            .map(|atom| [center, atom])
            .collect::<Vec<_>>();
        let assignment = assign(
            &read(&[CENTER, &section]).unwrap(),
            &structure(&[("CEN", &atoms)], &bonds),
        )
        .unwrap();
        torsions(&assignment)
            .into_iter()
            .map(|(atoms, k)| {
                (
                    atoms.map(|atom| assignment.structure.atoms[atom].name.clone()),
                    k,
                )
            })
            .collect::<Vec<_>>()
    };
    let rule = |classes: [&str; 4], k: f64| {
        format!(
            r#"<Improper class1="{}" class2="{}" class3="{}" class4="{}" periodicity1="2" phase1="3.14" k1="{k}"/>"#,
            classes[0], classes[1], classes[2], classes[3]
        )
    };
    let specific = rule(["X", "P", "P", "R"], 5.0);
    let wildcard = rule(["X", "", "", "R"], 6.0);
    // Third position holds the center; P precedes Q in the template.
    for order in [[0, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]] {
        let found = run("amber", &specific, order);
        assert_eq!(found, [(["P", "Q", "X", "R"].map(str::to_owned), 5.0)]);
        // With wildcards AMBER sorts by template position only.
        let found = run("amber", &wildcard, order);
        assert_eq!(found, [(["P", "Q", "X", "R"].map(str::to_owned), 6.0)]);
        // The CHARMM order puts the center first.
        let found = run("charmm", &specific, order);
        assert_eq!((&*found[0].0[0], &*found[0].0[3]), ("X", "R"));
    }
    let both = format!("{specific}{wildcard}{}", rule(["X", "R", "P", "P"], 7.0));
    let found = run("amber", &both, [0, 1, 2, 3]);
    assert_eq!(found[0].1, 7.0, "the last rule without wildcards applies");
    assert_eq!(run("smirnoff", &specific, [0, 1, 2, 3]).len(), 3);
}

#[test]
fn harmonic_forces_without_one_half_are_doubled() {
    let force_field = read(&[
        CENTER,
        r#"<CustomTorsionForce energy="k*(theta - theta0)^2">
            <PerTorsionParameter name="k"/><PerTorsionParameter name="theta0"/>
            <Improper class1="X" class2="P" class3="P" class4="R" k="8" theta0="0"/>
           </CustomTorsionForce>
           <AmoebaUreyBradleyForce><UreyBradley class1="P" class2="X" class3="P" k="9" d="0.2"/></AmoebaUreyBradleyForce>"#,
    ])
    .unwrap();
    let structure = structure(
        &[("CEN", &[("X", "N"), ("R", "C"), ("P", "H"), ("Q", "H")])],
        &[[0, 1], [0, 2], [0, 3]],
    );
    let assignment = assign(&force_field, &structure).unwrap();
    let doubled = assignment
        .hamiltonian
        .terms
        .iter()
        .filter_map(|term| match term {
            PotentialTerm::ImproperHarmonic {
                force_constant_kj_per_mol_rad2: k,
                ..
            }
            | PotentialTerm::UreyBradley {
                force_constant_kj_per_mol_nm2: k,
                ..
            } => Some(*k),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert_eq!(doubled, [18.0, 16.0]);
}

#[test]
fn templates_are_compared_and_chosen_by_name() {
    let residue = |name: &str, kind: &str, charge: f64, extra: &str| {
        format!(
            r#"<Residues><Residue name="{name}" {extra}><Atom name="NA" type="{kind}" charge="{charge}"/></Residue></Residues>"#
        )
    };
    let types = r#"<AtomTypes><Type name="n1" class="N" element="Na" mass="23"/><Type name="n2" class="N" element="Na" mass="23"/></AtomTypes>
        <NonbondedForce coulomb14scale="1" lj14scale="1"><UseAttributeFromResidue name="charge"/><Atom class="N" sigma="0.3" epsilon="0.4"/></NonbondedForce>"#;
    let ion = |name: &str| structure(&[(name, &[("NA", "Na")])], &[]);

    let same = [
        types,
        &residue("ION", "n1", 1.0, ""),
        &residue("NA", "n1", 1.0, ""),
    ];
    let report = assign(&read(&same).unwrap(), &ion("X")).unwrap().report;
    assert_eq!(report.residues[0].candidates, ["ION", "NA"]);

    let different = [
        types,
        &residue("ION", "n1", 1.0, ""),
        &residue("NA", "n2", 1.0, ""),
    ];
    let force_field = read(&different).unwrap();
    let report = assign(&force_field, &ion("NA")).unwrap().report;
    assert_eq!(report.residues[0].template, "NA");
    let message = error(assign(&force_field, &ion("X")));
    assert!(message.contains("residue X 1"), "{message}");
    assert!(
        message.contains("ION (") && message.contains("NA ("),
        "{message}"
    );
    let requested = AssignOptions {
        templates: [(ResidueId::from_raw(0), "ION".to_owned())].into(),
        ..AssignOptions::default()
    };
    let report = force_field.assign(&ion("X"), &requested).unwrap().report;
    assert_eq!(report.atoms[0].atom_type, "n1");

    let twice = [
        types,
        &residue("NA", "n1", 1.0, ""),
        &residue("NA", "n2", 1.0, ""),
    ];
    assert!(error(read(&twice)).contains("same override level"));
    let raised = [
        types,
        &residue("NA", "n1", 1.0, "override=\"1\""),
        &residue("NA", "n2", 1.0, ""),
    ];
    assert_eq!(
        read(&raised).unwrap().templates()[0].atoms[0].atom_type,
        "n1"
    );
}

#[test]
fn a_residue_without_a_template_is_described() {
    let force_field = read(&[CHAIN, CHAIN_BONDS]).unwrap();
    let short = structure(
        &[("CHN", &[("A", "C"), ("B", "N"), ("C", "O")])],
        &[[0, 1], [1, 2]],
    );
    let message = error(assign(&force_field, &short));
    assert!(message.contains("residue CHN 1"), "{message}");
    assert!(message.contains("lacks 1 S"), "{message}");
    let open = structure(
        &[("CHN", &[("A", "C"), ("B", "N"), ("C", "O"), ("D", "S")])],
        &[[0, 1], [1, 2]],
    );
    let message = error(assign(&force_field, &open));
    assert!(
        message.contains("2 bond(s) inside and 0 to other residues, template has 3 and 0"),
        "{message}"
    );
}

/// Residue N-C-S-H, linked N to C along the chain. `CAP` closes the N end, `TAIL`
/// the C end, and `BRIDGE` joins two sulfurs.
const PATCHED: &str = r#"
<AtomTypes>
 <Type name="n" class="n" element="N" mass="14"/><Type name="c" class="c" element="C" mass="12"/>
 <Type name="s" class="s" element="S" mass="32"/><Type name="ss" class="ss" element="S" mass="32"/>
 <Type name="h" class="h" element="H" mass="1"/>
</AtomTypes>
<Residues>
 <Residue name="CYS">
  <Atom name="N" type="n" charge="0"/><Atom name="C" type="c" charge="0"/>
  <Atom name="S" type="s" charge="-0.2"/><Atom name="H" type="h" charge="0.2"/>
  <Bond atomName1="N" atomName2="C"/><Bond atomName1="C" atomName2="S"/><Bond atomName1="S" atomName2="H"/>
  <ExternalBond atomName="N"/><ExternalBond atomName="C"/>
  <AllowPatch name="CAP"/><AllowPatch name="TAIL"/>
 </Residue>
</Residues>
<Patches>
 <Patch name="CAP"><AddAtom name="HN" type="h" charge="0.1"/><ChangeAtom name="N" type="n" charge="-0.1"/>
  <AddBond atomName1="N" atomName2="HN"/><RemoveExternalBond atomName="N"/></Patch>
 <Patch name="TAIL"><RemoveExternalBond atomName="C"/></Patch>
 <Patch name="BRIDGE" residues="2"><RemoveAtom name="1:H"/><RemoveAtom name="2:H"/>
  <ChangeAtom name="1:S" type="ss" charge="0"/><ChangeAtom name="2:S" type="ss" charge="0"/>
  <AddBond atomName1="1:S" atomName2="2:S"/><ApplyToResidue name="1:CYS"/><ApplyToResidue name="2:CYS"/></Patch>
</Patches>
<HarmonicBondForce><Bond class1="" class2="" length="0.1" k="1"/></HarmonicBondForce>
<HarmonicAngleForce><Angle class1="" class2="" class3="" angle="2" k="1"/></HarmonicAngleForce>
<NonbondedForce coulomb14scale="1" lj14scale="1">
 <UseAttributeFromResidue name="charge"/><Atom class="" sigma="0.3" epsilon="0.4"/>
</NonbondedForce>
"#;

#[test]
fn patches_combine_and_bridges_need_their_own_bond() {
    let force_field = read(&[PATCHED]).unwrap();
    // One capped residue on its own needs both ends patched.
    let single = structure(
        &[(
            "CYS",
            &[("N", "N"), ("C", "C"), ("S", "S"), ("H", "H"), ("HN", "H")],
        )],
        &[[0, 1], [1, 2], [2, 3], [0, 4]],
    );
    let report = assign(&force_field, &single).unwrap().report;
    assert_eq!(report.residues[0].template, "CYS-CAP-TAIL");

    // Residues 0 and 1 are linked, 2 and 3 stand alone; the bridges are 0-2 and
    // 1-3. Pairing the linked residues 0 and 1 would leave 2 and 3 without a
    // partner.
    let capped = [("N", "N"), ("C", "C"), ("S", "S"), ("HN", "H")];
    let inner = [("N", "N"), ("C", "C"), ("S", "S")];
    let bridged = structure(
        &[
            ("CYS", &capped),
            ("CYS", &inner),
            ("CYS", &capped),
            ("CYS", &capped),
        ],
        &[
            [0, 1],
            [1, 2],
            [0, 3],
            [4, 5],
            [5, 6],
            [7, 8],
            [8, 9],
            [7, 10],
            [11, 12],
            [12, 13],
            [11, 14],
            [1, 4],
            [2, 9],
            [6, 13],
        ],
    );
    let assignment = assign(&force_field, &bridged).unwrap();
    let templates = assignment
        .report
        .residues
        .iter()
        .map(|residue| residue.template.as_str())
        .collect::<Vec<_>>();
    assert_eq!(
        templates,
        [
            "CYS-CAP-BRIDGE",
            "CYS-TAIL-BRIDGE",
            "CYS-CAP-TAIL-BRIDGE",
            "CYS-CAP-TAIL-BRIDGE"
        ]
    );
    assert!(assignment
        .report
        .atoms
        .iter()
        .filter(|atom| atom.name == "S")
        .all(|atom| atom.atom_type == "ss"));

    // Without the bridge bond the sulfur has no template.
    let mut broken = bridged;
    broken.bonds.truncate(12);
    assert!(error(assign(&force_field, &broken)).contains("no patch makes it fit"));
}

#[test]
fn separate_lennard_jones_table_overrides_pairs_and_1_4_values() {
    let force_field = read(&[
        &CHAIN
            .replace("epsilon=\"0.4\"", "epsilon=\"0\"")
            .replace("epsilon=\"0.1\"", "epsilon=\"0\"")
            .replace("epsilon=\"0.9\"", "epsilon=\"0\""),
        CHAIN_BONDS,
        r#"<LennardJonesForce lj14scale="0.5">
            <Atom type="a" sigma="0.3" epsilon="0.4" sigma14="0.1" epsilon14="1.6"/>
            <Atom type="b" sigma="0.2" epsilon="0.1"/><Atom type="c" sigma="0.2" epsilon="0.1"/>
            <Atom type="d" sigma="0.5" epsilon="0.9"/>
            <NBFixPair type1="c" type2="a" sigma="0.7" epsilon="0.8"/>
           </LennardJonesForce>"#,
    ])
    .unwrap();
    let assignment = assign(&force_field, &chain()).unwrap();
    let pairwise = assignment.hamiltonian.pairwise.as_ref().unwrap();
    let lj = |first: usize, second: usize| {
        let lj = pairwise
            .lj_parameters(pairwise.type_indexes[first], pairwise.type_indexes[second])
            .unwrap();
        (lj.sigma.as_nm(), lj.epsilon_kj_per_mol)
    };
    assert_eq!(lj(0, 2), (0.7, 0.8));
    assert_eq!(lj(1, 2), (0.2, 0.1));
    let pair = &assignment.topology.exceptions[0];
    assert!((pair.lj_sigma.unwrap().as_nm() - 0.3).abs() < 1e-15);
    let expected = 0.5 * (1.6_f64 * 0.9).sqrt();
    assert!((pair.lj_epsilon_kj_per_mol.unwrap() - expected).abs() < 1e-15);

    let both = [CHAIN, CHAIN_BONDS, r#"<LennardJonesForce lj14scale="1"/>"#];
    assert!(error(read(&both)).contains("both <NonbondedForce> and <LennardJonesForce>"));
}

#[test]
fn virtual_sites_share_the_exclusions_of_their_parent() {
    let force_field = read(&[r#"
<AtomTypes>
 <Type name="o" class="o" element="O" mass="16"/><Type name="h" class="h" element="H" mass="1"/>
 <Type name="m" class="m" mass="0"/>
</AtomTypes>
<Residues><Residue name="HOH">
 <Atom name="O" type="o" charge="0"/><Atom name="H1" type="h" charge="0.5"/>
 <Atom name="H2" type="h" charge="0.5"/><Atom name="M" type="m" charge="-1"/>
 <Bond from="0" to="1"/><Bond from="0" to="2"/>
 <VirtualSite type="average3" siteName="M" atomName1="O" atomName2="H1" atomName3="H2" weight1="0.8" weight2="0.1" weight3="0.1"/>
</Residue></Residues>
<HarmonicBondForce><Bond class1="o" class2="h" length="0.1" k="1"/></HarmonicBondForce>
<HarmonicAngleForce><Angle class1="h" class2="o" class3="h" angle="2" k="1"/></HarmonicAngleForce>
<NonbondedForce coulomb14scale="1" lj14scale="1"><UseAttributeFromResidue name="charge"/>
 <Atom class="o" sigma="0.3" epsilon="0.6"/><Atom class="h" sigma="1" epsilon="0"/><Atom class="m" sigma="1" epsilon="0"/>
</NonbondedForce>"#])
    .unwrap();
    // The hydrogens are bonded, as in AMBER and CHARMM topologies. The site may
    // come before or after its parents.
    for site in [0, 3] {
        let mut atoms = vec![("O", "O"), ("H1", "H"), ("H2", "H")];
        atoms.insert(site, ("EPW", ""));
        let first = usize::from(site == 0);
        let bonds = [[0, 1], [0, 2], [1, 2]].map(|bond| bond.map(|atom| atom + first));
        let assignment = assign(&force_field, &structure(&[("WAT", &atoms)], &bonds)).unwrap();
        assert_eq!(assignment.structure.bonds.len(), 2);
        assert_eq!(assignment.topology.exclusions.len(), 6);
        assert!(assignment.topology.exceptions.is_empty());
        let virtual_site = &assignment.topology.virtual_sites[0];
        assert_eq!(virtual_site.atom.index(), site);
        assert_eq!(virtual_site.parents[0].index(), first);
        assert_eq!(
            virtual_site.geometry,
            VirtualSiteGeometry::Linear {
                weights: vec![0.8, 0.1, 0.1]
            }
        );
    }
}

#[test]
fn cmap_atoms_follow_the_direction_of_the_rule() {
    let grid = (0..16)
        .map(|value| value.to_string())
        .collect::<Vec<_>>()
        .join(" ");
    let run = |torsion: &str| {
        let text = CHAIN.replace(
            "<Residue name=\"CHN\">",
            "<Residue name=\"CHN\"><ExternalBond atomName=\"D\"/>",
        );
        let force_field = read(&[
            &text,
            CHAIN_BONDS,
            &format!(
                r#"<Residues><Residue name="END"><Atom name="E" type="b" charge="0"/><ExternalBond atomName="E"/></Residue></Residues>
                <HarmonicBondForce><Bond class1="D" class2="B" length="0.1" k="1"/></HarmonicBondForce>
                <HarmonicAngleForce><Angle class1="C" class2="D" class3="B" angle="1" k="1"/></HarmonicAngleForce>
                <CMAPTorsionForce><Map>{grid}</Map>{torsion}</CMAPTorsionForce>"#
            ),
        ])
        .unwrap();
        let chain = structure(
            &[
                ("CHN", &[("A", "C"), ("B", "N"), ("C", "O"), ("D", "S")]),
                ("END", &[("E", "N")]),
            ],
            &[[0, 1], [1, 2], [2, 3], [3, 4]],
        );
        let assignment = assign(&force_field, &chain).unwrap();
        assignment
            .hamiltonian
            .terms
            .iter()
            .find_map(|term| match term {
                PotentialTerm::Cmap { atoms, .. } => Some(atoms.map(|atom| atom.index())),
                _ => None,
            })
            .unwrap()
    };
    let forward = r#"<Torsion map="0" class1="A" class2="B" class3="C" class4="D" class5="B"/>"#;
    let backward = r#"<Torsion map="0" class1="B" class2="D" class3="C" class4="B" class5="A"/>"#;
    assert_eq!(run(forward), [0, 1, 2, 3, 4]);
    assert_eq!(run(backward), [4, 3, 2, 1, 0]);
}

#[test]
fn unsupported_and_inconsistent_files_are_rejected_with_their_line() {
    let cases = [
        ("<Script>pass</Script>", "0.xml:2: <Script>"),
        ("<GBSAOBCForce/>", "0.xml:2: <GBSAOBCForce>"),
        (
            r#"<CustomTorsionForce energy="k*theta"/>"#,
            "0.xml:2: torsion energy k*theta",
        ),
        (
            r#"<Residues><Residue name="A"><Atom name="A" type="?" charge="0"/></Residue></Residues>"#,
            "undefined atom type ?",
        ),
        ("", "no <NonbondedForce>"),
    ];
    for (text, expected) in cases {
        let message = error(read(&[text]));
        assert!(message.contains(expected), "{message}");
    }
    let scales = r#"<NonbondedForce coulomb14scale="0.6" lj14scale="0.25"/>"#;
    assert!(error(read(&[CHAIN, scales])).contains("1.xml:2: files disagree"));
    let script = "<InitializationScript>pass</InitializationScript>";
    assert_eq!(read(&[CHAIN, script]).unwrap().warnings.len(), 1);
}

#[test]
fn included_files_are_read_once_from_the_same_directory() {
    let directory = tempfile::tempdir().unwrap();
    let write = |name: &str, text: &str| {
        let path = directory.path().join(name);
        std::fs::write(&path, format!("<ForceField>{text}</ForceField>")).unwrap();
        path
    };
    write("chain.xml", CHAIN);
    let main = write(
        "main.xml",
        &format!("<Include file=\"chain.xml\"/><Include file=\"chain.xml\"/>{CHAIN_BONDS}"),
    );
    let force_field =
        OpenMMForceFieldReader::read_paths(&[main], OpenMMForceFieldReadOptions::default())
            .unwrap();
    assert_eq!(force_field.templates().len(), 1);
    assign(&force_field, &chain()).unwrap();
}
