//! Selection of the rule that applies to a group of atom types.

use std::collections::HashMap;

use crate::model::{ForceField, ImproperOrder, Rule, TypeSelector};
use crate::report::{MissingParameters, RuleCandidate, RuleConflict, TermKind};

#[derive(Debug, Clone, Copy)]
enum Selector {
    Any,
    Type(usize),
    Class(usize),
    /// Names a type or class that no loaded file defines.
    Never,
}

/// Atom types with their classes, both as indexes.
pub(crate) struct TypeTable<'a> {
    force_field: &'a ForceField,
    classes: HashMap<&'a str, usize>,
    class_of: Vec<usize>,
}

impl<'a> TypeTable<'a> {
    pub fn new(force_field: &'a ForceField) -> Self {
        let mut classes = HashMap::new();
        let class_of = force_field
            .atom_types
            .iter()
            .map(|atom_type| {
                let next = classes.len();
                *classes.entry(atom_type.class.as_str()).or_insert(next)
            })
            .collect();
        Self {
            force_field,
            classes,
            class_of,
        }
    }

    pub fn name(&self, index: usize) -> &'a str {
        &self.force_field.atom_types[index].name
    }

    fn compile(&self, selector: &TypeSelector) -> Selector {
        match selector {
            TypeSelector::Any => Selector::Any,
            TypeSelector::Type(name) => self
                .force_field
                .type_indexes
                .get(name)
                .map_or(Selector::Never, |index| Selector::Type(*index)),
            TypeSelector::Class(name) => self
                .classes
                .get(name.as_str())
                .map_or(Selector::Never, |index| Selector::Class(*index)),
        }
    }

    /// Whether an atom type satisfies a selector.
    pub fn matches(&self, selector: &TypeSelector, atom_type: usize) -> bool {
        self.accepts(self.compile(selector), atom_type)
    }

    fn accepts(&self, selector: Selector, atom_type: usize) -> bool {
        match selector {
            Selector::Any => true,
            Selector::Type(index) => index == atom_type,
            Selector::Class(index) => index == self.class_of[atom_type],
            Selector::Never => false,
        }
    }
}

/// Which of several matching rules applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Priority {
    /// First in file order.
    First,
    /// First without wildcards, else first with wildcards.
    SpecificFirst,
}

#[derive(Debug, Clone)]
pub(crate) struct Selection {
    pub rule: usize,
    /// The atoms match the rule in reverse order.
    pub reversed: bool,
}

/// Rules of one kind, with their choices cached per group of types.
pub(crate) struct RuleSet<'a, const N: usize, P> {
    table: &'a TypeTable<'a>,
    kind: TermKind,
    priority: Priority,
    rules: &'a [Rule<N, P>],
    selectors: Vec<[Selector; N]>,
    chosen: HashMap<[usize; N], Option<Selection>>,
    conflicts: HashMap<[usize; N], RuleConflict>,
    missing: HashMap<[usize; N], MissingParameters>,
}

impl<'a, const N: usize, P: PartialEq> RuleSet<'a, N, P> {
    pub fn new(
        table: &'a TypeTable<'a>,
        kind: TermKind,
        priority: Priority,
        rules: &'a [Rule<N, P>],
    ) -> Self {
        Self {
            table,
            kind,
            priority,
            rules,
            selectors: rules
                .iter()
                .map(|rule| std::array::from_fn(|index| table.compile(&rule.selectors[index])))
                .collect(),
            chosen: HashMap::new(),
            conflicts: HashMap::new(),
            missing: HashMap::new(),
        }
    }

    fn wildcard(&self, rule: usize) -> bool {
        self.rules[rule].selectors.contains(&TypeSelector::Any)
    }

    fn accepts(&self, rule: usize, types: impl Iterator<Item = usize>) -> bool {
        self.selectors[rule]
            .iter()
            .zip(types)
            .all(|(selector, atom_type)| self.table.accepts(*selector, atom_type))
    }

    /// Records rules that rank equally with the selected one but disagree.
    fn note_conflict(&mut self, types: [usize; N], atoms: [usize; N], rule: usize, all: &[usize]) {
        let wildcard = self.wildcard(rule);
        let equal = all
            .iter()
            .copied()
            .filter(|other| self.priority == Priority::First || self.wildcard(*other) == wildcard)
            .collect::<Vec<_>>();
        if equal
            .iter()
            .all(|other| self.rules[*other].parameters == self.rules[rule].parameters)
        {
            return;
        }
        let conflict = RuleConflict {
            kind: self.kind,
            types: self.names(types),
            atoms: atoms.to_vec(),
            occurrences: 0,
            candidates: equal
                .iter()
                .map(|other| RuleCandidate {
                    source: self.rules[*other].source.to_string(),
                    wildcard: self.wildcard(*other),
                    selected: *other == rule,
                })
                .collect(),
        };
        self.conflicts.insert(types, conflict);
    }

    fn names(&self, types: [usize; N]) -> Vec<String> {
        types
            .iter()
            .map(|index| self.table.name(*index).to_owned())
            .collect()
    }

    fn count(&mut self, types: [usize; N]) {
        if let Some(conflict) = self.conflicts.get_mut(&types) {
            conflict.occurrences += 1;
        }
    }

    /// Selects a rule for atoms in chain order, which may match either way round.
    pub fn select(&mut self, types: [usize; N], atoms: [usize; N]) -> Option<Selection> {
        if !self.chosen.contains_key(&types) {
            let forward = |rule: usize| self.accepts(rule, types.iter().copied());
            let backward = |rule: usize| self.accepts(rule, types.iter().rev().copied());
            let all = (0..self.rules.len())
                .filter(|rule| forward(*rule) || backward(*rule))
                .collect::<Vec<_>>();
            let rule = match self.priority {
                Priority::First => all.first(),
                Priority::SpecificFirst => all
                    .iter()
                    .find(|rule| !self.wildcard(**rule))
                    .or(all.first()),
            }
            .copied();
            let selection = rule.map(|rule| Selection {
                rule,
                reversed: !forward(rule),
            });
            if let Some(rule) = rule {
                self.note_conflict(types, atoms, rule, &all);
            }
            self.chosen.insert(types, selection);
        }
        self.count(types);
        let selection = self.chosen[&types].clone();
        if selection.is_none() {
            self.note_missing(types, atoms);
        }
        selection
    }

    fn note_missing(&mut self, types: [usize; N], atoms: [usize; N]) {
        // One entry for both directions.
        let reversed = std::array::from_fn(|index| types[N - 1 - index]);
        let key = types.min(reversed);
        let kind = self.kind;
        let names = self.names(types);
        self.missing
            .entry(key)
            .or_insert_with(|| MissingParameters {
                kind,
                types: names,
                atoms: atoms.to_vec(),
                occurrences: 0,
            })
            .occurrences += 1;
    }

    pub fn finish(self) -> (Vec<RuleConflict>, Vec<MissingParameters>) {
        let mut conflicts = self.conflicts.into_values().collect::<Vec<_>>();
        conflicts.sort_by(|left, right| left.atoms.cmp(&right.atoms));
        let mut missing = self.missing.into_values().collect::<Vec<_>>();
        missing.sort_by(|left, right| left.atoms.cmp(&right.atoms));
        (conflicts, missing)
    }
}

/// Positions of the outer atoms, as indexes 1 to 3 into `[center, a, b, c]`.
const PERMUTATIONS: [[usize; 3]; 6] = [
    [1, 2, 3],
    [1, 3, 2],
    [2, 1, 3],
    [2, 3, 1],
    [3, 1, 2],
    [3, 2, 1],
];

/// Atom facts the improper orderings compare.
#[derive(Debug, Clone, Copy)]
pub(crate) struct ImproperAtom<'a> {
    pub atom: usize,
    pub atom_type: usize,
    pub residue: usize,
    /// Position in the residue template.
    pub template_index: usize,
    pub element: Option<&'a str>,
    pub mass_da: f64,
}

impl<P: PartialEq> RuleSet<'_, 4, P> {
    /// Selects an improper rule for a center and three neighbors, and the order
    /// in which the neighbors match its last three positions.
    ///
    /// The last rule without wildcards wins, else the first with wildcards.
    pub fn select_improper(&mut self, atoms: [ImproperAtom<'_>; 4]) -> Option<(usize, [usize; 3])> {
        let types = atoms.map(|atom| atom.atom_type);
        let arrange = |set: &Self, rule: usize| {
            PERMUTATIONS.into_iter().find(|order| {
                set.accepts(
                    rule,
                    [types[0], types[order[0]], types[order[1]], types[order[2]]].into_iter(),
                )
            })
        };
        if !self.chosen.contains_key(&types) {
            let all = (0..self.rules.len())
                .filter(|rule| arrange(self, *rule).is_some())
                .collect::<Vec<_>>();
            let rule = all
                .iter()
                .rfind(|rule| !self.wildcard(**rule))
                .or(all.first())
                .copied();
            if let Some(rule) = rule {
                self.note_conflict(types, atoms.map(|atom| atom.atom), rule, &all);
            }
            self.chosen.insert(
                types,
                rule.map(|rule| Selection {
                    rule,
                    reversed: false,
                }),
            );
        }
        self.count(types);
        let rule = self.chosen[&types].as_ref()?.rule;
        arrange(self, rule).map(|order| (rule, order))
    }

    /// Whether the rule has a wildcard at any position.
    pub fn is_wildcard(&self, rule: usize) -> bool {
        self.wildcard(rule)
    }
}

/// Atoms of the torsion that represents an improper, in the order the force
/// field's convention gives. The three neighbors come in rule order.
pub(crate) fn improper_atoms(
    order: ImproperOrder,
    wildcard: bool,
    center: ImproperAtom<'_>,
    neighbors: [ImproperAtom<'_>; 3],
) -> [usize; 4] {
    let [mut second, mut third, mut fourth] = neighbors;
    let later = |left: &ImproperAtom<'_>, right: &ImproperAtom<'_>| {
        (left.residue, left.template_index) > (right.residue, right.template_index)
    };
    match (order, wildcard) {
        (ImproperOrder::Smirnoff, _) | (ImproperOrder::Charmm, false) => {
            [center.atom, second.atom, third.atom, fourth.atom]
        }
        (ImproperOrder::Default, _) | (ImproperOrder::Charmm, true) => {
            let carbon = |atom: &ImproperAtom<'_>| atom.element == Some("C");
            let swap = if second.element == third.element {
                second.atom > third.atom
            } else {
                !carbon(&second) && (carbon(&third) || second.mass_da < third.mass_da)
            };
            if swap {
                std::mem::swap(&mut second, &mut third);
            }
            [second.atom, third.atom, center.atom, fourth.atom]
        }
        (ImproperOrder::Amber, wildcard) => {
            // Rules without wildcards sort atoms of one type, the others atoms
            // of one element, except for the last comparison.
            let alike = |left: &ImproperAtom<'_>, right: &ImproperAtom<'_>| {
                if wildcard {
                    left.element == right.element
                } else {
                    left.atom_type == right.atom_type
                }
            };
            if alike(&second, &fourth) && later(&second, &fourth) {
                std::mem::swap(&mut second, &mut fourth);
            }
            if alike(&third, &fourth) && later(&third, &fourth) {
                std::mem::swap(&mut third, &mut fourth);
            }
            if (wildcard || alike(&second, &third)) && later(&second, &third) {
                std::mem::swap(&mut second, &mut third);
            }
            [second.atom, third.atom, center.atom, fourth.atom]
        }
    }
}
