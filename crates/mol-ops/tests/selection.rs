#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{AtomId, MolError, NewAtom, Structure};
use mol_ops::{AtomRecord, MissingFieldPolicy, Selection, SelectionOptions, SelectionValue};

fn structure() -> Structure {
    let mut structure = Structure::new();
    let chain = structure
        .add_chain("A", Some("chain-a".to_owned()))
        .unwrap();
    let residue_10 = structure.add_residue("MOL", Some(10), Some(chain)).unwrap();
    let residue_20 = structure.add_residue("HOH", Some(20), Some(chain)).unwrap();
    for (name, element, residue) in [
        ("C1", Some("C"), residue_10),
        ("H1", Some("H"), residue_10),
        ("O1", Some("O"), residue_20),
        ("H2", Some("H"), residue_20),
        ("X1", None, residue_20),
    ] {
        let mut atom = NewAtom::new(name).with_residue(residue, Some(chain));
        if let Some(element) = element {
            atom = atom.with_element(element);
        }
        structure.add_atom(atom).unwrap();
    }
    structure
}

fn selected(source: &str, structure: &Structure, options: SelectionOptions) -> Vec<AtomId> {
    Selection::parse(source)
        .unwrap()
        .evaluate(structure, options)
        .unwrap()
        .atoms
}

#[test]
fn boolean_precedence_and_parentheses_are_fixed() {
    let structure = structure();
    assert_eq!(
        selected(
            "name == C* or name == H* and resid == 20",
            &structure,
            SelectionOptions::default()
        ),
        vec![AtomId::from_raw(0), AtomId::from_raw(3)]
    );
    assert_eq!(
        selected(
            "(name == C* or name == H*) and resid == 20",
            &structure,
            SelectionOptions::default()
        ),
        vec![AtomId::from_raw(3)]
    );
    assert_eq!(
        selected(
            "not name == C* and name == H?",
            &structure,
            SelectionOptions::default()
        ),
        vec![AtomId::from_raw(1), AtomId::from_raw(3)]
    );
}

#[test]
fn wildcard_patterns_and_case_rules_match_the_contract() {
    let structure = structure();
    assert_eq!(
        selected("name == H?", &structure, SelectionOptions::default()),
        vec![AtomId::from_raw(1), AtomId::from_raw(3)]
    );
    assert_eq!(
        selected("name == *1", &structure, SelectionOptions::default()),
        vec![
            AtomId::from_raw(0),
            AtomId::from_raw(1),
            AtomId::from_raw(2),
            AtomId::from_raw(4)
        ]
    );
    assert_eq!(
        selected(
            "ELEMENT == c",
            &structure,
            SelectionOptions {
                missing_field: MissingFieldPolicy::Skip,
            }
        ),
        vec![AtomId::from_raw(0)]
    );
    assert!(selected("name == c*", &structure, SelectionOptions::default()).is_empty());
    assert_eq!(
        selected(
            "name == C* or name == C1",
            &structure,
            SelectionOptions::default()
        ),
        vec![AtomId::from_raw(0)]
    );
}

#[test]
fn quoted_strings_and_escapes_are_decoded() {
    let mut structure = Structure::new();
    structure
        .add_atom(NewAtom::new("C\"1").with_element("C"))
        .unwrap();
    structure
        .add_atom(NewAtom::new("C\\1").with_element("C"))
        .unwrap();
    structure
        .add_atom(NewAtom::new("C\n1").with_element("C"))
        .unwrap();
    assert_eq!(
        selected(
            "name == \"C\\\"1\"",
            &structure,
            SelectionOptions::default()
        ),
        vec![AtomId::from_raw(0)]
    );
    assert_eq!(
        selected("name == 'C\\\\1'", &structure, SelectionOptions::default()),
        vec![AtomId::from_raw(1)]
    );
    assert_eq!(
        selected("name == \"C\\n1\"", &structure, SelectionOptions::default()),
        vec![AtomId::from_raw(2)]
    );
}

#[test]
fn missing_fields_error_by_default_and_can_be_skipped() {
    let structure = structure();
    let error = Selection::parse("element == C")
        .unwrap()
        .evaluate(&structure, SelectionOptions::default())
        .unwrap_err();
    assert!(error.to_string().contains("atom 4"));
    assert!(error.to_string().contains("element"));

    let options = SelectionOptions {
        missing_field: MissingFieldPolicy::Skip,
    };
    assert_eq!(
        selected("element == C", &structure, options),
        vec![AtomId::from_raw(0)]
    );
    assert_eq!(
        selected("not element == O and resid == 20", &structure, options),
        vec![AtomId::from_raw(3), AtomId::from_raw(4)]
    );
}

#[test]
fn residue_selection_uses_source_numbers() {
    let structure = structure();
    assert_eq!(
        selected("resid == 20", &structure, SelectionOptions::default()),
        vec![
            AtomId::from_raw(2),
            AtomId::from_raw(3),
            AtomId::from_raw(4)
        ]
    );
    assert_eq!(
        selected(
            "resid != 20 and resid == 10",
            &structure,
            SelectionOptions::default()
        ),
        vec![AtomId::from_raw(0), AtomId::from_raw(1)]
    );
}

#[test]
fn parser_rejects_unknown_vocabulary_and_type_errors_with_positions() {
    for source in [
        "lipid",
        "name = C1",
        "resid == \"10\"",
        "name == 1",
        "(name == C1",
        "name == C1 name == H1",
    ] {
        let error = Selection::parse(source).unwrap_err();
        let MolError::Diagnostic { diagnostic } = error else {
            panic!("expected diagnostic for {source:?}");
        };
        assert_eq!(diagnostic.field.as_deref(), Some("selection"));
        assert!(diagnostic.line.is_some());
        assert!(diagnostic.column.is_some());
    }
    let error = Selection::parse("name == C1\nprotein").unwrap_err();
    let MolError::Diagnostic { diagnostic } = error else {
        panic!("expected diagnostic");
    };
    assert_eq!(diagnostic.line, Some(2));
    assert_eq!(diagnostic.column, Some(1));
}

#[test]
fn lexer_rejects_malformed_strings_and_bad_comparators() {
    for source in [
        "name == \"C1",
        "name == 'C1",
        "name == \"C\\q\"",
        "name ! C1",
        "name === C1",
        "",
    ] {
        assert!(Selection::parse(source).is_err(), "accepted {source:?}");
    }
}

#[test]
fn typed_ast_preserves_predicate_values_and_spans() {
    let selection = Selection::parse("name == C*").unwrap();
    let mol_ops::SelectionExpression::Predicate {
        field,
        comparator,
        value,
        span,
    } = selection.expression()
    else {
        panic!("expected predicate");
    };
    assert_eq!(field, &mol_ops::SelectionField::Name);
    assert_eq!(comparator, &mol_ops::SelectionComparator::Eq);
    assert_eq!(value, &SelectionValue::Pattern("C*".to_owned()));
    assert_eq!(span.start, 0);
    assert_eq!(span.len, "name == C*".len());
}

#[test]
fn negative_residue_numbers_are_selectable() {
    let mut structure = Structure::new();
    for number in [-3, 3] {
        let residue = structure.add_residue("GLY", Some(number), None).unwrap();
        structure
            .add_atom(NewAtom::new("CA").with_residue(residue, None))
            .unwrap();
    }
    let result = Selection::parse("resid == -3")
        .unwrap()
        .evaluate(&structure, SelectionOptions::default())
        .unwrap();
    assert_eq!(result.atoms, [AtomId::from_raw(0)]);
}

/// Atom name, residue name, residue number, chain.
const RECORDS: [(&str, &str, i32, &str); 12] = [
    ("N", "NALA", 1, "A"),
    ("CA", "NALA", 1, "A"),
    ("HB1", "NALA", 1, "A"),
    ("CB", "HIE", 2, "A"),
    ("O", "GLY", 3, "B"),
    ("P", "DA5", 4, "1"),
    ("O", "HOH", 5, "W"),
    ("H1", "HOH", 5, "W"),
    ("CA", "CA", 6, "W"),
    ("Na+", "Na+", 7, "W"),
    ("C1", "LIG", -8, "L"),
    ("C2", "LIG", -8, "L"),
];

fn select_records(source: &str) -> Vec<usize> {
    let records = RECORDS
        .iter()
        .enumerate()
        .map(|(index, (name, residue, number, chain))| AtomRecord {
            name,
            element: None,
            residue_name: Some(residue),
            residue_number: Some(*number),
            chain: Some(chain),
            serial: Some(index as u32 * 10 + 100),
        });
    Selection::parse(source)
        .unwrap()
        .evaluate_records(records, SelectionOptions::default())
        .unwrap()
        .atoms
        .into_iter()
        .map(AtomId::index)
        .collect()
}

#[test]
fn classes_follow_the_versioned_vocabulary() {
    assert_eq!(select_records("protein"), [0, 1, 2, 3, 4]);
    assert_eq!(select_records("protein and not name H*"), [0, 1, 3, 4]);
    assert_eq!(select_records("Backbone"), [0, 1, 4]);
    assert_eq!(select_records("water"), [6, 7]);
    // The calcium ion shares its name with the alpha carbon.
    assert_eq!(select_records("ion"), [8, 9]);
    assert_eq!(select_records("nucleic"), [5]);
    assert_eq!(select_records("all").len(), RECORDS.len());
    assert!(select_records("none").is_empty());
    assert_eq!(
        select_records("not (protein or nucleic or water or ion)"),
        [10, 11]
    );
    let nameless = [AtomRecord {
        name: "C",
        ..AtomRecord::default()
    }];
    let selection = Selection::parse("protein").unwrap();
    assert!(selection
        .evaluate_records(nameless, SelectionOptions::default())
        .is_err());
    let all = Selection::parse("all").unwrap();
    assert_eq!(
        all.evaluate_records(nameless, SelectionOptions::default())
            .unwrap()
            .len(),
        1
    );
}

#[test]
fn integer_fields_support_ranges_and_ordering() {
    assert_eq!(select_records("resid 2:4"), [3, 4, 5]);
    assert_eq!(select_records("resid != -8:5"), [8, 9]);
    assert_eq!(select_records("resid < 0"), [10, 11]);
    assert_eq!(select_records("index <= 1 or index > 10"), [0, 1, 11]);
    assert_eq!(select_records("index>=11"), [11]);
    assert_eq!(select_records("serial == 130"), [3]);
    for source in [
        "resid 4:2",
        "resid < 2:4",
        "resid 1:x",
        "name < C",
        "index == 99999999999999999999",
    ] {
        assert!(Selection::parse(source).is_err(), "accepted {source:?}");
    }
}

#[test]
fn values_without_an_operator_form_a_list() {
    assert_eq!(select_records("name N CA and chain A"), [0, 1]);
    assert_eq!(
        select_records("resname LIG 'HOH' and not name H*"),
        [6, 10, 11]
    );
    assert_eq!(select_records("resid 1 3:4"), [0, 1, 2, 4, 5]);
    assert_eq!(select_records("chain 1 L"), [5, 10, 11]);
    assert_eq!(select_records("chain == 1"), [5]);
    assert!(Selection::parse("name").is_err());
    assert!(Selection::parse("name and water").is_err());
}

#[test]
fn long_lists_and_deep_nesting_do_not_exhaust_the_stack() {
    // A thread with little stack, as in a C program.
    std::thread::Builder::new()
        .stack_size(1024 * 1024)
        .spawn(|| {
            let list = (0..200_000).map(|index| format!(" {index}"));
            assert_eq!(
                select_records(&format!("index{}", list.collect::<String>())).len(),
                12
            );
            let terms = vec!["index == 3"; 100_000];
            assert_eq!(select_records(&terms.join(" or ")), [3]);
            assert_eq!(select_records(&terms.join(" and ")), [3]);
            let nested =
                |levels: usize| format!("{}index 3{}", "(".repeat(levels), ")".repeat(levels));
            assert_eq!(select_records(&nested(200)), [3]);
            assert_eq!(
                select_records(&format!("{}index 3", "not ".repeat(200))),
                [3]
            );
            for source in [nested(100_000), "not ".repeat(100_000)] {
                let error = Selection::parse(source).unwrap_err().to_string();
                assert!(error.contains("nested too deeply"));
            }
        })
        .unwrap()
        .join()
        .unwrap();
}
