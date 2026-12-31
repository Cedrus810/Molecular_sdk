//! Bond perception from interatomic distances.

use std::collections::HashMap;

use mol_core::{AtomId, Cell, MinimumImage, MolError, MolResult, Periodicity, Structure};

/// Added to the sum of two covalent radii, as in Open Babel.
const TOLERANCE_NM: f64 = 0.045;

/// Covalent radii in nm from Cordero et al., Dalton Trans. 2008, 2832. Carbon is
/// the sp3 value; Mn, Fe, and Co are the low-spin values.
const COVALENT_RADII_NM: [(&str, f64); 36] = [
    ("H", 0.031),
    ("LI", 0.128),
    ("BE", 0.096),
    ("B", 0.084),
    ("C", 0.076),
    ("N", 0.071),
    ("O", 0.066),
    ("F", 0.057),
    ("NA", 0.166),
    ("MG", 0.141),
    ("AL", 0.121),
    ("SI", 0.111),
    ("P", 0.107),
    ("S", 0.105),
    ("CL", 0.102),
    ("K", 0.203),
    ("CA", 0.176),
    ("MN", 0.139),
    ("FE", 0.132),
    ("CO", 0.126),
    ("NI", 0.124),
    ("CU", 0.132),
    ("ZN", 0.122),
    ("GA", 0.122),
    ("GE", 0.120),
    ("AS", 0.119),
    ("SE", 0.120),
    ("BR", 0.120),
    ("RB", 0.220),
    ("SR", 0.195),
    ("AG", 0.145),
    ("CD", 0.144),
    ("I", 0.139),
    ("CS", 0.244),
    ("BA", 0.215),
    ("HG", 0.132),
];

/// Finds covalent bonds: pairs closer than the sum of their covalent radii plus
/// 0.045 nm. A hydrogen bonds only to its closest partner, in its own residue when
/// there is one: freshly solvated boxes can hold closer contacts between waters.
/// Atoms alone in their residue, such as ions, and atoms without an element take
/// no part.
///
/// Distances cannot tell a bond from a clash, so check the result against known
/// chemistry, for example by matching residue templates.
pub fn perceive_bonds(
    structure: &Structure,
    positions: &[f64],
    cell: Option<&Cell>,
) -> MolResult<Vec<[AtomId; 2]>> {
    if positions.len() != structure.atoms.len() * 3 {
        return Err(MolError::invalid(
            "bond perception needs one position per atom",
        ));
    }
    if positions.iter().any(|value| !value.is_finite()) {
        return Err(MolError::invalid(
            "bond perception needs finite coordinates",
        ));
    }
    let radii = radii(structure)?;
    let active = (0..radii.len())
        .filter_map(|index| radii[index].map(|radius| (index, radius)))
        .collect::<Vec<_>>();
    let largest = active.iter().map(|(_, radius)| *radius).fold(0.0, f64::max);
    let periodic = cell.filter(|cell| {
        cell.periodicity
            .iter()
            .all(|axis| *axis == Periodicity::Periodic)
    });
    let grid = Grid::new(&active, positions, periodic, 2.0 * largest + TOLERANCE_NM)?;
    let image = periodic.map(MinimumImage::new).transpose()?;

    let mut pairs = Vec::new();
    for (first, first_radius) in &active {
        for second in grid.near(*first) {
            let Some(second_radius) = radii[second].filter(|_| second > *first) else {
                continue;
            };
            let mut displacement = std::array::from_fn(|axis| {
                positions[3 * second + axis] - positions[3 * first + axis]
            });
            if let Some(image) = &image {
                displacement = image.apply(displacement)?;
            }
            let distance = displacement
                .iter()
                .map(|value| value * value)
                .sum::<f64>()
                .sqrt();
            if distance < first_radius + second_radius + TOLERANCE_NM {
                let outside = structure.atoms[*first].residue != structure.atoms[second].residue;
                pairs.push((outside, distance, *first, second));
            }
        }
    }
    // The first bond of a hydrogen in this order is the one to keep.
    pairs.sort_by(|left, right| {
        (left.0.cmp(&right.0))
            .then(left.1.total_cmp(&right.1))
            .then((left.2, left.3).cmp(&(right.2, right.3)))
    });
    let mut bonded_hydrogen = vec![false; structure.atoms.len()];
    let mut bonds = Vec::new();
    for (_, _, first, second) in pairs {
        let hydrogens = [first, second].map(|atom| is_hydrogen(structure, atom));
        if [first, second]
            .iter()
            .zip(hydrogens)
            .any(|(atom, hydrogen)| hydrogen && bonded_hydrogen[*atom])
        {
            continue;
        }
        for (atom, hydrogen) in [first, second].into_iter().zip(hydrogens) {
            bonded_hydrogen[atom] |= hydrogen;
        }
        bonds.push([structure.atoms[first].id, structure.atoms[second].id]);
    }
    bonds.sort_unstable();
    Ok(bonds)
}

fn is_hydrogen(structure: &Structure, atom: usize) -> bool {
    structure.atoms[atom]
        .element
        .as_deref()
        .is_some_and(|element| element.eq_ignore_ascii_case("H"))
}

/// Radius of every atom that can bond.
fn radii(structure: &Structure) -> MolResult<Vec<Option<f64>>> {
    let table = COVALENT_RADII_NM.into_iter().collect::<HashMap<_, _>>();
    let mut sizes = HashMap::new();
    for atom in &structure.atoms {
        *sizes.entry(atom.residue).or_insert(0_usize) += 1;
    }
    structure
        .atoms
        .iter()
        .map(|atom| {
            let alone = atom.residue.is_some() && sizes[&atom.residue] == 1;
            let Some(element) = atom.element.as_ref().filter(|_| !alone) else {
                return Ok(None);
            };
            table
                .get(element.to_ascii_uppercase().as_str())
                .copied()
                .map(Some)
                .ok_or_else(|| {
                    MolError::unsupported(format!(
                        "no covalent radius for element {element} of atom {} ({})",
                        atom.id.index(),
                        atom.name
                    ))
                })
        })
        .collect()
}

/// Atoms sorted into boxes at least as wide as the longest bond.
struct Grid {
    counts: [usize; 3],
    periodic: bool,
    place: HashMap<usize, [usize; 3]>,
    boxes: HashMap<[usize; 3], Vec<usize>>,
}

impl Grid {
    fn new(
        active: &[(usize, f64)],
        positions: &[f64],
        cell: Option<&Cell>,
        width: f64,
    ) -> MolResult<Self> {
        let point = |atom: usize| [0, 1, 2].map(|axis| positions[3 * atom + axis]);
        let mut place = HashMap::with_capacity(active.len());
        let counts;
        if let Some(cell) = cell {
            // The rows of the inverse cell have the inverse plane spacings as
            // lengths, measured here through fractional coordinates.
            let origin = cell.fractional_coordinates([0.0; 3])?;
            let mut gradients = [[0.0; 3]; 3];
            for axis in 0..3 {
                let mut unit = [0.0; 3];
                unit[axis] = 1.0;
                let fractional = cell.fractional_coordinates(unit)?;
                for direction in 0..3 {
                    gradients[direction][axis] = fractional[direction] - origin[direction];
                }
            }
            counts = gradients.map(|gradient| {
                let spacing = 1.0
                    / gradient
                        .iter()
                        .map(|value| value * value)
                        .sum::<f64>()
                        .sqrt();
                ((spacing / width).floor() as usize).max(1)
            });
            for (atom, _) in active {
                let fractional = cell.fractional_coordinates(point(*atom))?;
                place.insert(
                    *atom,
                    std::array::from_fn(|axis| {
                        let value = fractional[axis].rem_euclid(1.0);
                        ((value * counts[axis] as f64) as usize).min(counts[axis] - 1)
                    }),
                );
            }
        } else {
            let mut low = [f64::INFINITY; 3];
            for (atom, _) in active {
                for (axis, value) in point(*atom).into_iter().enumerate() {
                    low[axis] = low[axis].min(value);
                }
            }
            counts = [usize::MAX; 3];
            for (atom, _) in active {
                let point = point(*atom);
                place.insert(
                    *atom,
                    std::array::from_fn(|axis| ((point[axis] - low[axis]) / width) as usize),
                );
            }
        }
        let mut boxes = HashMap::<_, Vec<usize>>::new();
        for (atom, _) in active {
            boxes.entry(place[atom]).or_default().push(*atom);
        }
        Ok(Self {
            counts,
            periodic: cell.is_some(),
            place,
            boxes,
        })
    }

    /// Atoms in the box of `atom` and the boxes around it.
    fn near(&self, atom: usize) -> Vec<usize> {
        let Some(center) = self.place.get(&atom) else {
            return Vec::new();
        };
        let mut around = Vec::with_capacity(27);
        for step in 0..27_usize {
            let steps = [step / 9, step / 3 % 3, step % 3];
            let mut place = [0; 3];
            let mut inside = true;
            for axis in 0..3 {
                // `steps` counts 0, 1, 2 for one box back, none, one ahead.
                place[axis] = if self.periodic {
                    (center[axis] + self.counts[axis] + steps[axis] - 1) % self.counts[axis]
                } else if let Some(value) = (center[axis] + steps[axis]).checked_sub(1) {
                    value
                } else {
                    inside = false;
                    0
                };
            }
            if inside {
                around.push(place);
            }
        }
        // Small cells reach one box from several sides.
        around.sort_unstable();
        around.dedup();
        around
            .iter()
            .filter_map(|place| self.boxes.get(place))
            .flatten()
            .copied()
            .collect()
    }
}
