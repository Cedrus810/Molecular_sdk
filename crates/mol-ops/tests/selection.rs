#![allow(clippy::unwrap_used, clippy::expect_used)]

use mol_core::{AtomId, MolError, NewAtom, Structure};
use mol_ops::{MissingFieldPolicy, Selection, SelectionOptions, SelectionValue};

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
        "protein",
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
