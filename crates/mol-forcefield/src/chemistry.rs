//! Molecular graph with rings and aromaticity, as SMARTS patterns see it.

use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};

use mol_core::{atomic_number, BondOrder, MolError, MolResult, Structure};

#[derive(Debug, Clone)]
pub(crate) struct ChemAtom {
    pub element: u8,
    pub charge: i32,
    pub aromatic: bool,
    pub hydrogens: usize,
    /// Sum of bond orders.
    pub valence: usize,
    /// Size of the smallest ring through the atom; zero outside rings.
    pub smallest_ring: usize,
    pub ring_bonds: usize,
    /// Neighbor and bond index.
    pub neighbors: Vec<(usize, usize)>,
}

#[derive(Debug, Clone)]
pub(crate) struct ChemBond {
    pub atoms: [usize; 2],
    pub order: u8,
    pub aromatic: bool,
    pub in_ring: bool,
}

#[derive(Debug, Clone)]
pub(crate) struct ChemGraph {
    pub atoms: Vec<ChemAtom>,
    pub bonds: Vec<ChemBond>,
}

type Ring = Vec<usize>;

impl ChemGraph {
    /// The structure needs elements, formal charges, and Kekulé bond orders.
    pub fn new(structure: &Structure) -> MolResult<Self> {
        let mut atoms = Vec::with_capacity(structure.atoms.len());
        for atom in &structure.atoms {
            let label = || format!("atom {} ({})", atom.id.index(), atom.name);
            let element = atom
                .element
                .as_deref()
                .and_then(atomic_number)
                .ok_or_else(|| MolError::invalid(format!("{} has no element", label())))?;
            let charge = atom.formal_charge.ok_or_else(|| {
                MolError::invalid(format!(
                    "{} has no formal charge; environment matching needs a format that states them, such as SDF",
                    label()
                ))
            })?;
            if charge.fract() != 0.0 {
                return Err(MolError::invalid(format!(
                    "{} has the fractional formal charge {charge}",
                    label()
                )));
            }
            atoms.push(ChemAtom {
                element,
                charge: charge as i32,
                aromatic: false,
                hydrogens: 0,
                valence: 0,
                smallest_ring: 0,
                ring_bonds: 0,
                neighbors: Vec::new(),
            });
        }
        let mut bonds = Vec::with_capacity(structure.bonds.len());
        for bond in &structure.bonds {
            let ends = [bond.first.index(), bond.second.index()];
            let order = match bond.order {
                BondOrder::Single => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                BondOrder::Aromatic | BondOrder::Unknown => {
                    return Err(MolError::invalid(format!(
                        "the bond between atoms {} and {} is {}; environment matching needs single, double, and triple bonds",
                        ends[0],
                        ends[1],
                        if bond.order == BondOrder::Aromatic {
                            "written as aromatic"
                        } else {
                            "of unknown order"
                        }
                    )));
                }
            };
            for (from, to) in [(ends[0], ends[1]), (ends[1], ends[0])] {
                atoms[from].neighbors.push((to, bonds.len()));
                atoms[from].valence += usize::from(order);
            }
            bonds.push(ChemBond {
                atoms: ends,
                order,
                aromatic: false,
                in_ring: false,
            });
        }
        let mut graph = Self { atoms, bonds };
        for index in 0..graph.atoms.len() {
            graph.atoms[index].hydrogens = graph.atoms[index]
                .neighbors
                .iter()
                .filter(|(other, _)| graph.atoms[*other].element == 1)
                .count();
        }
        graph.mark_ring_bonds();
        let rings = graph.ring_basis();
        for ring in &rings {
            for atom in ring {
                let smallest = &mut graph.atoms[*atom].smallest_ring;
                if *smallest == 0 || ring.len() < *smallest {
                    *smallest = ring.len();
                }
            }
        }
        graph.mark_aromatic(&rings);
        Ok(graph)
    }

    /// Rules would silently see other environments without the hydrogens.
    pub fn require_hydrogens(&self, structure: &Structure) -> MolResult<()> {
        for (atom, info) in structure.atoms.iter().zip(&self.atoms) {
            let expected = match info.element {
                6 => 4 - info.charge.abs(),
                7 | 15 => 3 + info.charge,
                8 | 16 => 2 + info.charge,
                _ => continue,
            };
            if usize::try_from(expected).is_ok_and(|expected| info.valence < expected) {
                return Err(MolError::invalid(format!(
                    "atom {} ({}) has {} bond(s) fewer than its element and charge need; environment matching needs every hydrogen",
                    atom.id.index(),
                    atom.name,
                    expected - info.valence as i32
                )));
            }
        }
        Ok(())
    }

    pub fn bond_between(&self, first: usize, second: usize) -> Option<usize> {
        self.atoms[first]
            .neighbors
            .iter()
            .find(|(other, _)| *other == second)
            .map(|(_, bond)| *bond)
    }

    /// A bond is in a ring unless it is a bridge. Iterative depth-first search
    /// with discovery times.
    fn mark_ring_bonds(&mut self) {
        let count = self.atoms.len();
        let mut found = vec![0_usize; count];
        let mut low = vec![0_usize; count];
        let mut time = 0;
        for bond in &mut self.bonds {
            bond.in_ring = true;
        }
        for root in 0..count {
            if found[root] != 0 {
                continue;
            }
            time += 1;
            found[root] = time;
            low[root] = time;
            // Atom, bond that led there, next neighbor to visit.
            let mut stack = vec![(root, usize::MAX, 0)];
            while let Some(&(atom, through, next)) = stack.last() {
                if let Some(&(other, bond)) = self.atoms[atom].neighbors.get(next) {
                    if let Some(top) = stack.last_mut() {
                        top.2 += 1;
                    }
                    if bond == through {
                        continue;
                    }
                    if found[other] == 0 {
                        time += 1;
                        found[other] = time;
                        low[other] = time;
                        stack.push((other, bond, 0));
                    } else {
                        low[atom] = low[atom].min(found[other]);
                    }
                } else {
                    stack.pop();
                    if let Some(&(parent, ..)) = stack.last() {
                        low[parent] = low[parent].min(low[atom]);
                        if low[atom] > found[parent] {
                            self.bonds[through].in_ring = false;
                        }
                    }
                }
            }
        }
        for bond in &self.bonds {
            if bond.in_ring {
                for atom in bond.atoms {
                    self.atoms[atom].ring_bonds += 1;
                }
            }
        }
    }

    fn ring_neighbors(&self, atom: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.atoms[atom]
            .neighbors
            .iter()
            .copied()
            .filter(|(_, bond)| self.bonds[*bond].in_ring)
    }

    /// Ring systems: groups of atoms joined by ring bonds.
    fn ring_systems(&self) -> Vec<Vec<usize>> {
        let mut seen = vec![false; self.atoms.len()];
        let mut systems = Vec::new();
        for start in 0..self.atoms.len() {
            if self.atoms[start].ring_bonds == 0 || std::mem::replace(&mut seen[start], true) {
                continue;
            }
            let mut system = vec![start];
            let mut next = 0;
            while next < system.len() {
                for (other, _) in self.ring_neighbors(system[next]) {
                    if !std::mem::replace(&mut seen[other], true) {
                        system.push(other);
                    }
                }
                next += 1;
            }
            systems.push(system);
        }
        systems
    }

    /// Smallest set of smallest rings, by Horton's method on each ring system.
    fn ring_basis(&self) -> Vec<Ring> {
        let mut basis = Vec::new();
        for system in self.ring_systems() {
            let bonds = system
                .iter()
                .flat_map(|atom| self.ring_neighbors(*atom).map(|(_, bond)| bond))
                .collect::<BTreeSet<_>>();
            let wanted = bonds.len() + 1 - system.len();
            let mut candidates = Vec::new();
            for start in &system {
                let parents = self.shortest_paths(*start);
                for bond in &bonds {
                    let [first, second] = self.bonds[*bond].atoms;
                    let path = |mut atom: usize| {
                        let mut path = vec![atom];
                        while let Some(parent) = parents.get(&atom).copied().flatten() {
                            path.push(parent);
                            atom = parent;
                        }
                        path
                    };
                    let (left, right) = (path(first), path(second));
                    // The paths may meet only at the start.
                    let shared = left.iter().filter(|atom| right.contains(atom)).count();
                    if shared != 1 || left.len() + right.len() < 4 {
                        continue;
                    }
                    let ring = left
                        .iter()
                        .rev()
                        .chain(right.iter().take(right.len() - 1))
                        .copied()
                        .collect::<Ring>();
                    candidates.push(ring);
                }
            }
            candidates.sort_by_key(Vec::len);
            basis.extend(self.independent(candidates, wanted));
        }
        basis
    }

    fn shortest_paths(&self, start: usize) -> HashMap<usize, Option<usize>> {
        let mut parents = HashMap::from([(start, None)]);
        let mut queue = VecDeque::from([start]);
        while let Some(atom) = queue.pop_front() {
            for (other, _) in self.ring_neighbors(atom) {
                if let std::collections::hash_map::Entry::Vacant(entry) = parents.entry(other) {
                    entry.insert(Some(atom));
                    queue.push_back(other);
                }
            }
        }
        parents
    }

    fn ring_bonds(&self, ring: &Ring) -> BTreeSet<usize> {
        (0..ring.len())
            .filter_map(|index| self.bond_between(ring[index], ring[(index + 1) % ring.len()]))
            .collect()
    }

    /// Keeps rings that are not sums of shorter ones, up to `wanted`.
    fn independent(&self, candidates: Vec<Ring>, wanted: usize) -> Vec<Ring> {
        let mut rows = Vec::<BTreeSet<usize>>::new();
        let mut kept = Vec::new();
        for ring in candidates {
            if kept.len() == wanted {
                break;
            }
            let mut rest = self.ring_bonds(&ring);
            for row in &rows {
                if row.first().is_some_and(|pivot| rest.contains(pivot)) {
                    rest = rest.symmetric_difference(row).copied().collect();
                }
            }
            if let Some(pivot) = rest.first().copied() {
                for row in &mut rows {
                    if row.contains(&pivot) {
                        *row = row.symmetric_difference(&rest).copied().collect();
                    }
                }
                rows.push(rest);
                kept.push(ring);
            }
        }
        kept
    }

    /// The MDL model: every ring atom is carbon or nitrogen and gives one pi
    /// electron through its only double bond, which lies in the ring system.
    fn mark_aromatic(&mut self, rings: &[Ring]) {
        /// Larger fusions add nothing for the ring systems of organic molecules.
        const LARGEST_FUSION: usize = 6;
        let gives_electron = |atom: usize| {
            let info = &self.atoms[atom];
            let mut multiple = info
                .neighbors
                .iter()
                .filter(|(_, bond)| self.bonds[*bond].order > 1);
            matches!(info.element, 6 | 7)
                && matches!(
                    (multiple.next(), multiple.next()),
                    (Some((_, bond)), None)
                        if self.bonds[*bond].order == 2 && self.bonds[*bond].in_ring
                )
        };
        let candidates = rings
            .iter()
            .filter(|ring| ring.iter().all(|atom| gives_electron(*atom)))
            .map(|ring| (ring.clone(), self.ring_bonds(ring)))
            .collect::<Vec<_>>();
        let aromatic_count = |count: usize| count >= 6 && count % 4 == 2;
        let mut atoms = HashSet::new();
        let mut bonds = HashSet::new();
        // Fused combinations, grown ring by ring from their lowest member.
        let mut done = vec![false; candidates.len()];
        let mut fusions = (0..candidates.len())
            .map(|index| BTreeSet::from([index]))
            .collect::<BTreeSet<_>>();
        for _ in 0..LARGEST_FUSION {
            for fusion in &fusions {
                if fusion.iter().all(|ring| done[*ring]) {
                    continue;
                }
                let mut outline = BTreeSet::<usize>::new();
                for ring in fusion {
                    outline = outline
                        .symmetric_difference(&candidates[*ring].1)
                        .copied()
                        .collect();
                }
                let around = outline
                    .iter()
                    .flat_map(|bond| self.bonds[*bond].atoms)
                    .collect::<BTreeSet<_>>();
                if aromatic_count(around.len()) {
                    for ring in fusion {
                        done[*ring] = true;
                    }
                    atoms.extend(around);
                    bonds.extend(outline);
                }
            }
            if done.iter().all(|done| *done) {
                break;
            }
            fusions = fusions
                .iter()
                .flat_map(|fusion| {
                    (0..candidates.len())
                        .filter(|ring| {
                            !fusion.contains(ring)
                                && fusion.iter().any(|member| {
                                    !candidates[*member].1.is_disjoint(&candidates[*ring].1)
                                })
                        })
                        .map(|ring| {
                            let mut grown = fusion.clone();
                            grown.insert(ring);
                            grown
                        })
                        .collect::<Vec<_>>()
                })
                .collect();
        }
        for atom in atoms {
            self.atoms[atom].aromatic = true;
        }
        for bond in bonds {
            self.bonds[bond].aromatic = true;
        }
    }
}
