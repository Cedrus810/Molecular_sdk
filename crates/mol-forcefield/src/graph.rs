//! Matching of residues to templates by elements and bonds.

use std::collections::HashMap;

/// Atoms of one residue or template.
#[derive(Debug, Clone, Default)]
pub(crate) struct ResidueGraph {
    pub names: Vec<String>,
    /// Upper-case element symbols; `None` for extra particles.
    pub elements: Vec<Option<String>>,
    pub neighbors: Vec<Vec<usize>>,
    /// Bonds to other residues, per atom.
    pub external: Vec<usize>,
}

/// Correspondence from residue atoms to template atoms.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Match {
    pub atoms: Vec<usize>,
    /// Equivalence class of each residue atom under element and bonding.
    pub classes: Vec<usize>,
}

impl ResidueGraph {
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// Element counts, used to skip templates that cannot match.
    pub fn signature(&self) -> Vec<(Option<String>, usize)> {
        let mut counts = std::collections::BTreeMap::new();
        for element in &self.elements {
            *counts.entry(element.clone()).or_insert(0) += 1;
        }
        counts.into_iter().collect()
    }

    /// Finds an isomorphism that keeps elements, bonds, and external bond counts.
    /// Among equivalent atoms, one with the same name is preferred.
    pub fn match_template(&self, template: &Self) -> Option<Match> {
        if self.len() != template.len() || self.len() == 0 {
            return None;
        }
        let (classes, template_classes) = refine(self, template)?;
        let order = search_order(self, &classes);
        let mut candidates = vec![Vec::new(); self.len()];
        for (atom, list) in candidates.iter_mut().enumerate() {
            *list = (0..template.len())
                .filter(|other| template_classes[*other] == classes[atom])
                .collect();
            list.sort_by_key(|other| template.names[*other] != self.names[atom]);
        }
        let mut atoms = vec![usize::MAX; self.len()];
        let mut used = vec![false; template.len()];
        search(self, template, &order, &candidates, &mut atoms, &mut used)
            .then_some(Match { atoms, classes })
    }
}

/// Colors the atoms of both graphs until no color splits further. Returns `None`
/// when the color counts differ, which rules out an isomorphism.
fn refine(first: &ResidueGraph, second: &ResidueGraph) -> Option<(Vec<usize>, Vec<usize>)> {
    let mut palette = HashMap::new();
    let mut initial = |graph: &ResidueGraph| {
        (0..graph.len())
            .map(|atom| {
                let key = (
                    graph.elements[atom].clone(),
                    graph.neighbors[atom].len(),
                    graph.external[atom],
                );
                let next = palette.len();
                *palette.entry(key).or_insert(next)
            })
            .collect::<Vec<_>>()
    };
    let mut colors = (initial(first), initial(second));
    let mut count = palette.len();
    loop {
        if histogram(&colors.0) != histogram(&colors.1) {
            return None;
        }
        let mut palette = HashMap::new();
        let mut next_colors = |graph: &ResidueGraph, colors: &[usize]| {
            (0..graph.len())
                .map(|atom| {
                    let mut around = graph.neighbors[atom]
                        .iter()
                        .map(|other| colors[*other])
                        .collect::<Vec<_>>();
                    around.sort_unstable();
                    let next = palette.len();
                    *palette.entry((colors[atom], around)).or_insert(next)
                })
                .collect::<Vec<_>>()
        };
        let next = (
            next_colors(first, &colors.0),
            next_colors(second, &colors.1),
        );
        colors = next;
        if palette.len() == count {
            return (histogram(&colors.0) == histogram(&colors.1)).then_some(colors);
        }
        count = palette.len();
    }
}

fn histogram(colors: &[usize]) -> HashMap<usize, usize> {
    let mut counts = HashMap::new();
    for color in colors {
        *counts.entry(*color).or_insert(0) += 1;
    }
    counts
}

/// Starts from the rarest colors and then follows bonds.
fn search_order(graph: &ResidueGraph, classes: &[usize]) -> Vec<usize> {
    let sizes = histogram(classes);
    let mut starts = (0..graph.len()).collect::<Vec<_>>();
    starts.sort_by_key(|atom| (sizes[&classes[*atom]], *atom));
    let mut order = Vec::with_capacity(graph.len());
    let mut seen = vec![false; graph.len()];
    for start in starts {
        if std::mem::replace(&mut seen[start], true) {
            continue;
        }
        let mut next = order.len();
        order.push(start);
        while next < order.len() {
            for neighbor in &graph.neighbors[order[next]] {
                if !std::mem::replace(&mut seen[*neighbor], true) {
                    order.push(*neighbor);
                }
            }
            next += 1;
        }
    }
    order
}

/// Depth-first search with an explicit stack, so long residues cannot exhaust
/// the call stack.
fn search(
    graph: &ResidueGraph,
    template: &ResidueGraph,
    order: &[usize],
    candidates: &[Vec<usize>],
    atoms: &mut [usize],
    used: &mut [bool],
) -> bool {
    let mut choices = vec![0; order.len()];
    let mut depth = 0;
    while depth < order.len() {
        let atom = order[depth];
        if atoms[atom] != usize::MAX {
            used[atoms[atom]] = false;
            atoms[atom] = usize::MAX;
        }
        let found = candidates[atom]
            .iter()
            .enumerate()
            .skip(choices[depth])
            .find(|(_, other)| {
                !used[**other]
                    && graph.neighbors[atom].iter().all(|neighbor| {
                        atoms[*neighbor] == usize::MAX
                            || template.neighbors[**other].contains(&atoms[*neighbor])
                    })
            });
        if let Some((choice, other)) = found {
            choices[depth] = choice + 1;
            atoms[atom] = *other;
            used[*other] = true;
            depth += 1;
        } else {
            choices[depth] = 0;
            if depth == 0 {
                return false;
            }
            depth -= 1;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    fn graph(atoms: &[(&str, &str)], bonds: &[[usize; 2]], external: &[usize]) -> ResidueGraph {
        let mut graph = ResidueGraph {
            names: atoms.iter().map(|atom| atom.0.to_owned()).collect(),
            elements: atoms.iter().map(|atom| Some(atom.1.to_owned())).collect(),
            neighbors: vec![Vec::new(); atoms.len()],
            external: vec![0; atoms.len()],
        };
        for [first, second] in bonds {
            graph.neighbors[*first].push(*second);
            graph.neighbors[*second].push(*first);
        }
        for atom in external {
            graph.external[*atom] += 1;
        }
        graph
    }

    #[test]
    fn names_choose_among_equivalent_atoms_only() {
        let bonds = [[0, 1], [1, 2], [1, 3]];
        let template = graph(
            &[("C", "C"), ("N", "N"), ("HA", "H"), ("HB", "H")],
            &bonds,
            &[0],
        );
        let residue = graph(
            &[("C", "C"), ("N", "N"), ("HB", "H"), ("HA", "H")],
            &bonds,
            &[0],
        );
        assert_eq!(
            residue.match_template(&template).unwrap().atoms,
            [0, 1, 3, 2]
        );
        let swapped = graph(
            &[("N", "C"), ("C", "N"), ("X", "H"), ("Y", "H")],
            &bonds,
            &[0],
        );
        assert_eq!(
            swapped.match_template(&template).unwrap().atoms,
            [0, 1, 2, 3]
        );
        let detached = graph(
            &[("C", "C"), ("N", "N"), ("HA", "H"), ("HB", "H")],
            &bonds,
            &[],
        );
        assert!(detached.match_template(&template).is_none());
    }

    /// Two hexagons and one 12-ring look the same to color refinement.
    #[test]
    fn rings_with_equal_colors_are_told_apart() {
        let atoms = vec![("C", "C"); 12];
        let ring = |start: usize, size: usize| {
            (0..size).map(move |index| [start + index, start + (index + 1) % size])
        };
        let pair = graph(
            &atoms,
            &ring(0, 6).chain(ring(6, 6)).collect::<Vec<_>>(),
            &[],
        );
        let large = graph(&atoms, &ring(0, 12).collect::<Vec<_>>(), &[]);
        assert!(pair.match_template(&large).is_none());
        assert!(large.match_template(&large).is_some());
        assert!(pair.match_template(&pair).is_some());
    }

    /// Without refinement, two unequal tails with interchangeable hydrogens make
    /// the search exponential.
    #[test]
    fn long_branched_chains_match_quickly() {
        let build = |tails: [usize; 2]| {
            let mut atoms = vec![("P", "P")];
            let mut bonds = Vec::new();
            for tail in tails {
                let mut previous = 0;
                for _ in 0..tail {
                    let carbon = atoms.len();
                    atoms.extend([("C", "C"), ("H", "H"), ("H", "H")]);
                    bonds.extend([
                        [previous, carbon],
                        [carbon, carbon + 1],
                        [carbon, carbon + 2],
                    ]);
                    previous = carbon;
                }
            }
            graph(&atoms, &bonds, &[])
        };
        let matched = build([40, 41]).match_template(&build([41, 40])).unwrap();
        assert_eq!(matched.atoms.len(), 1 + 3 * 81);
        assert!(build([40, 41]).match_template(&build([42, 39])).is_none());
    }
}
