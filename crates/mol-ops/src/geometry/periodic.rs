//! Molecule reconstruction and trajectory unwrapping under periodic boundaries.

use mol_core::{AtomId, Cell, Frame, MolError, MolResult, Periodicity};
use serde::{Deserialize, Serialize};

use super::align::{center_of_geometry, center_of_mass};
use super::connectivity::{atom_id, Connectivity};

/// Finds the lattice translation that brings a displacement to its minimum image.
struct ImageFinder {
    cell: Cell,
    inverse: [[f64; 3]; 3],
    /// Displacements shorter than this are certainly their own minimum image.
    safe_radius: f64,
}

impl ImageFinder {
    fn new(cell: &Cell) -> MolResult<Self> {
        if cell.periodicity.contains(&Periodicity::Unknown) {
            return Err(MolError::unsupported(
                "periodic reconstruction requires known periodicity",
            ));
        }
        let inverse = cell.inverse()?.vectors;
        // Every nonzero lattice vector is at least one perpendicular width long.
        let safe_radius = (0..3)
            .filter(|axis| cell.periodicity[*axis] == Periodicity::Periodic)
            .map(|axis| {
                0.5 / (0..3)
                    .map(|row| inverse[row][axis].powi(2))
                    .sum::<f64>()
                    .sqrt()
            })
            .fold(f64::INFINITY, f64::min);
        Ok(Self {
            cell: *cell,
            inverse,
            safe_radius,
        })
    }

    fn fractional(&self, vector: [f64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|axis| {
            (0..3)
                .map(|row| vector[row] * self.inverse[row][axis])
                .sum()
        })
    }

    fn translation(&self, shift: [i64; 3]) -> [f64; 3] {
        [0, 1, 2].map(|axis| {
            (0..3)
                .map(|row| shift[row] as f64 * self.cell.vectors[row][axis])
                .sum()
        })
    }

    /// Integer lattice shift to add to `displacement`.
    fn shift(&self, displacement: [f64; 3]) -> MolResult<[i64; 3]> {
        let fractional = self.fractional(displacement);
        let mut shift = [0_i64; 3];
        for axis in 0..3 {
            if self.cell.periodicity[axis] == Periodicity::Periodic {
                shift[axis] = -(fractional[axis].round() as i64);
            }
        }
        let rounded = add(displacement, self.translation(shift));
        if norm_squared(rounded) < self.safe_radius * self.safe_radius {
            return Ok(shift);
        }
        let exact = self.cell.minimum_image(displacement)?;
        let difference = self.fractional(sub(exact, displacement));
        for axis in 0..3 {
            if self.cell.periodicity[axis] == Periodicity::Periodic {
                shift[axis] = difference[axis].round() as i64;
            }
        }
        Ok(shift)
    }
}

/// Result of [`make_whole`].
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct WholeReport {
    pub molecules: usize,
    /// Molecules with at least one translated atom.
    pub repaired_molecules: usize,
    pub moved_atoms: usize,
}

/// Rebuilds molecules split across periodic boundaries.
///
/// Each molecule keeps the image of its lowest atom, and every other atom is
/// moved by whole lattice vectors, so untouched atoms keep identical
/// coordinates. A molecule bonded to its own periodic image has no whole form
/// and is rejected. Every bond must be shorter than half the cell, because the
/// nearest image is taken as the bonded one.
pub fn make_whole(
    positions: &mut [f64],
    cell: &Cell,
    connectivity: &Connectivity,
) -> MolResult<WholeReport> {
    check_positions(positions, connectivity.atom_count())?;
    let images = ImageFinder::new(cell)?;
    let atom_count = connectivity.atom_count();
    let mut shifts = vec![None::<[i64; 3]>; atom_count];
    let mut report = WholeReport::default();
    let mut queue = Vec::new();
    for start in 0..atom_count {
        if shifts[start].is_some() {
            continue;
        }
        report.molecules += 1;
        shifts[start] = Some([0; 3]);
        queue.clear();
        queue.push((atom_id(start), [0_i64; 3]));
        let mut cursor = 0;
        let mut moved = 0;
        while cursor < queue.len() {
            let (atom, atom_shift) = queue[cursor];
            cursor += 1;
            moved += usize::from(atom_shift != [0; 3]);
            for neighbor in connectivity.neighbors(atom) {
                let bond = images.shift(sub(
                    point(positions, neighbor.index()),
                    point(positions, atom.index()),
                ))?;
                let expected = [0, 1, 2].map(|axis| atom_shift[axis] + bond[axis]);
                match shifts[neighbor.index()] {
                    None => {
                        shifts[neighbor.index()] = Some(expected);
                        queue.push((*neighbor, expected));
                    }
                    Some(existing) if existing != expected => {
                        // An exact half-cell bond has two equally near images;
                        // either one closes the ring.
                        let applied = [0, 1, 2].map(|axis| existing[axis] - atom_shift[axis]);
                        if !equally_near(&images, positions, atom, *neighbor, bond, applied) {
                            return Err(MolError::invalid(format!(
                                "atoms {atom} and {neighbor} connect a molecule to its own periodic image; it cannot be made whole"
                            )));
                        }
                    }
                    Some(_) => {}
                }
            }
        }
        report.moved_atoms += moved;
        report.repaired_molecules += usize::from(moved > 0);
    }
    for (index, shift) in shifts.into_iter().enumerate() {
        if let Some(shift) = shift.filter(|shift| *shift != [0; 3]) {
            translate(positions, index, images.translation(shift));
        }
    }
    Ok(report)
}

fn equally_near(
    images: &ImageFinder,
    positions: &[f64],
    first: AtomId,
    second: AtomId,
    nearest: [i64; 3],
    applied: [i64; 3],
) -> bool {
    let raw = sub(
        point(positions, second.index()),
        point(positions, first.index()),
    );
    let length = |shift| norm_squared(add(raw, images.translation(shift))).sqrt();
    let scale = raw.iter().map(|value| value.abs()).fold(1.0, f64::max);
    (length(nearest) - length(applied)).abs() <= 1.0e-12 * scale
}

/// Point of a molecule that decides which cell the molecule belongs to.
#[derive(Debug, Clone, Copy)]
pub enum MoleculeCenter<'a> {
    Geometry,
    /// Masses in Da, one per atom.
    Mass(&'a [f64]),
}

/// Moves each whole molecule so that its center lies inside the cell.
///
/// Call [`make_whole`] first; the center of a split molecule is meaningless.
/// Returns the number of molecules moved.
pub fn wrap_molecules(
    positions: &mut [f64],
    cell: &Cell,
    molecules: &[Vec<AtomId>],
    center: MoleculeCenter<'_>,
) -> MolResult<usize> {
    let images = ImageFinder::new(cell)?;
    let mut moved = 0;
    for molecule in molecules.iter().filter(|molecule| !molecule.is_empty()) {
        let point = match center {
            MoleculeCenter::Geometry => center_of_geometry(positions, molecule)?,
            MoleculeCenter::Mass(masses) => center_of_mass(positions, masses, molecule)?,
        };
        let fractional = images.fractional(point);
        let mut shift = [0_i64; 3];
        for axis in 0..3 {
            if cell.periodicity[axis] == Periodicity::Periodic {
                shift[axis] = -(fractional[axis].floor() as i64);
            }
        }
        if shift != [0; 3] {
            let translation = images.translation(shift);
            for atom in molecule {
                translate(positions, atom.index(), translation);
            }
            moved += 1;
        }
    }
    Ok(moved)
}

/// What [`FrameUnwrapper::unwrap`] observed between two frames.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct UnwrapReport {
    /// Longest displacement of any atom since the previous frame.
    pub largest_displacement_nm: f64,
    /// Displacements at or above this length may have crossed the cell more
    /// than once, so their unwrapped position is not certain.
    pub safe_displacement_nm: Option<f64>,
    /// The step interval is longer than the first interval of the trajectory.
    pub skipped_frames: bool,
}

impl UnwrapReport {
    pub fn is_certain(&self) -> bool {
        self.safe_displacement_nm
            .is_none_or(|safe| self.largest_displacement_nm < safe)
    }
}

/// Removes periodic jumps from consecutive frames of one trajectory.
///
/// Positions accumulate the minimum-image displacement between consecutive
/// frames, which stays valid when the cell fluctuates. The first frame is kept
/// as it is, so make it whole beforehand when whole molecules are wanted.
#[derive(Debug, Clone, Default)]
pub struct FrameUnwrapper {
    previous: Option<Previous>,
    first_interval: Option<i64>,
}

#[derive(Debug, Clone)]
struct Previous {
    wrapped: Vec<f64>,
    unwrapped: Vec<f64>,
    step: Option<i64>,
}

impl FrameUnwrapper {
    pub fn new() -> Self {
        Self::default()
    }

    /// Replaces the positions of `frame` with unwrapped positions.
    ///
    /// The frame must carry a cell. On error the frame and the unwrapper are
    /// left unchanged.
    pub fn unwrap(&mut self, frame: &mut Frame) -> MolResult<UnwrapReport> {
        let cell = *frame
            .cell()
            .ok_or_else(|| MolError::invalid("trajectory unwrapping requires a cell"))?;
        let images = ImageFinder::new(&cell)?;
        let safe = images.safe_radius;
        let mut report = UnwrapReport {
            safe_displacement_nm: safe.is_finite().then_some(safe),
            ..UnwrapReport::default()
        };
        let wrapped = frame.positions().to_vec();
        let Some(previous) = &mut self.previous else {
            self.previous = Some(Previous {
                unwrapped: wrapped.clone(),
                wrapped,
                step: frame.step(),
            });
            return Ok(report);
        };
        if previous.wrapped.len() != wrapped.len() {
            return Err(MolError::invalid(
                "particle count changed while unwrapping a trajectory",
            ));
        }
        let mut unwrapped = previous.unwrapped.clone();
        let mut largest = 0.0_f64;
        for index in 0..wrapped.len() / 3 {
            let raw = sub(point(&wrapped, index), point(&previous.wrapped, index));
            let displacement = add(raw, images.translation(images.shift(raw)?));
            largest = largest.max(norm_squared(displacement));
            translate(&mut unwrapped, index, displacement);
        }
        report.largest_displacement_nm = largest.sqrt();
        if let (Some(before), Some(now)) = (previous.step, frame.step()) {
            let interval = now.saturating_sub(before);
            report.skipped_frames = interval > *self.first_interval.get_or_insert(interval);
        }
        frame.set_positions_from_slice(&unwrapped)?;
        previous.wrapped = wrapped;
        previous.unwrapped = unwrapped;
        previous.step = frame.step();
        Ok(report)
    }
}

fn check_positions(positions: &[f64], atom_count: usize) -> MolResult<()> {
    if positions.len() != atom_count * 3 {
        return Err(MolError::invalid(
            "position and connectivity atom counts disagree",
        ));
    }
    if positions.iter().any(|value| !value.is_finite()) {
        return Err(MolError::invalid("positions must all be finite"));
    }
    Ok(())
}

fn point(positions: &[f64], index: usize) -> [f64; 3] {
    [0, 1, 2].map(|axis| positions[index * 3 + axis])
}

fn translate(positions: &mut [f64], index: usize, translation: [f64; 3]) {
    for axis in 0..3 {
        positions[index * 3 + axis] += translation[axis];
    }
}

fn add(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|axis| first[axis] + second[axis])
}

fn sub(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [0, 1, 2].map(|axis| first[axis] - second[axis])
}

fn norm_squared(vector: [f64; 3]) -> f64 {
    vector.iter().map(|value| value * value).sum()
}
