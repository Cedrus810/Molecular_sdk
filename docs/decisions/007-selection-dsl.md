# ADR 007: P3 Selection DSL v1

Date: 2026-12-24  
Status: accepted; implemented and locally validated

> Extended by [ADR 010](010-merge-and-geometry.md): vocabulary v2 adds fields,
> classes, ranges, and value lists. Everything below still holds for v1 syntax.

## Context

E01 needs a deterministic atom-selection language over `Structure`. The first
version must support `name`, `element`, and `resid`, boolean operators,
parentheses, wildcard patterns, missing-field policy, and source-positioned
errors. Classifications such as `protein` require a versioned vocabulary and
are outside v1.

## Decision

Add a `mol-ops` crate with `Selection`, `SelectionExpression`, and
`SelectionResult`. `Selection::parse` performs lexing, parsing, and type
checking; `Selection::evaluate` returns matching `AtomId`s in structure order.

### Grammar

```text
expression := or
or         := and (OR and)*
and        := unary (AND unary)*
unary      := NOT unary | primary
primary    := '(' expression ')' | predicate
predicate  := FIELD ('==' | '!=') VALUE
FIELD      := name | element | resid
VALUE      := quoted_string | bare_word | integer
```

- `and`, `or`, `not`, and field names are case-insensitive.
- Operator precedence is `not` > `and` > `or`; parentheses override it.
- Both single- and double-quoted strings are accepted. Supported escapes are
  `\\`, `\'`, `\"`, `\n`, `\r`, and `\t`.
- `name` and `element` values are wildcard patterns: `*` matches any sequence
  and `?` matches one character. Name matching is case-sensitive; element
  matching is ASCII case-insensitive.
- `resid` matches `Residue::source_number` and requires a nonnegative integer
  that fits in `u32`.
- Unknown fields, invalid comparators, wrong value types, trailing tokens, and
  malformed strings produce `MolError::Diagnostic` with line/column and the
  field `selection`.

### Missing fields and vocabulary

- `SelectionOptions::default()` uses `MissingFieldPolicy::Error`. A predicate
  that needs a missing `element` or `residue` fails with the atom ID and field
  in the diagnostic.
- `MissingFieldPolicy::Skip` treats a missing field as a non-match for that
  predicate and continues evaluation.
- `SELECTION_VOCABULARY_VERSION` is `1`. Unknown classification keywords such
  as `protein` are rejected rather than guessed.

### Evaluation

- Results preserve `Structure::atoms` order and contain each `AtomId` at most
  once.
- `not` applies to the truth value of its operand; missing fields under `Skip`
  therefore make `not element == "X"` true for atoms without an element.
- The evaluator does not mutate the structure or allocate per-atom strings
  beyond temporary wildcard matching state.

## Consequences

The v1 DSL is small, deterministic, and suitable for CLI and editing workflows.
It does not yet provide numeric ranges, spatial predicates, chain selection,
backbone/backbone-classification vocabularies, or regular expressions. Those
require explicit versioned extensions and tests.
