//! Data for the benchmarks. Everything follows from the arguments, so runs on
//! different machines work on the same numbers.

use std::path::Path;

use molecular_sdk::{
    load_system, merge_systems, Cell, Frame, LoadedSystem, MergeOptions, MolResult,
    ParticleMetadata, Periodicity, StructureMetadata, SystemLoadOptions, Time,
};

/// Three-site waters on a cubic lattice of 0.31 nm, close to the density of water.
pub struct WaterBox {
    pub metadata: StructureMetadata,
    side: usize,
    spacing_nm: f64,
}

impl WaterBox {
    /// A box with `side` waters along each edge.
    pub fn new(side: usize) -> Self {
        let mut particles = Vec::with_capacity(3 * side.pow(3));
        for molecule in 0..side.pow(3) {
            for (name, element) in [("OW", "O"), ("HW1", "H"), ("HW2", "H")] {
                let mut particle = ParticleMetadata::new(name);
                particle.element = Some(element.to_owned());
                particle.residue_name = Some("SOL".to_owned());
                particle.residue_number = Some((molecule % 9999 + 1) as i32);
                particles.push(particle);
            }
        }
        Self {
            metadata: StructureMetadata {
                particles,
                bonds: Vec::new(),
            },
            side,
            spacing_nm: 0.31,
        }
    }

    pub fn atom_count(&self) -> usize {
        self.metadata.particles.len()
    }

    /// Pairs of bonded atoms.
    pub fn bonds(&self) -> impl Iterator<Item = (usize, usize)> {
        (0..self.side.pow(3)).flat_map(|molecule| {
            let oxygen = 3 * molecule;
            [(oxygen, oxygen + 1), (oxygen, oxygen + 2)]
        })
    }

    /// Frame `index`: every water swings about its lattice point and turns, and atoms
    /// outside the cell are put back one by one, which splits molecules.
    pub fn frame(&self, index: usize) -> MolResult<Frame> {
        let edge = self.side as f64 * self.spacing_nm;
        let mut positions = Vec::with_capacity(3 * self.atom_count());
        let mut velocities = Vec::with_capacity(3 * self.atom_count());
        for molecule in 0..self.side.pow(3) {
            let place = [
                molecule / (self.side * self.side),
                molecule / self.side % self.side,
                molecule % self.side,
            ];
            let phase = molecule as f64 * 0.7 + index as f64 * 0.3;
            let (sin, cos) = phase.sin_cos();
            let center: [f64; 3] = std::array::from_fn(|axis| {
                place[axis] as f64 * self.spacing_nm + 0.03 * (phase + axis as f64).sin()
            });
            // An O-H bond of 0.09572 nm and an angle of 104.52 degrees.
            for offset in [[0.0, 0.0], [0.0757, 0.0586], [-0.0757, 0.0586]] {
                let turned = [
                    offset[0] * cos - offset[1] * sin,
                    offset[0] * sin + offset[1] * cos,
                    0.0,
                ];
                for axis in 0..3 {
                    positions.push((center[axis] + turned[axis]).rem_euclid(edge));
                    velocities.push(0.5 * (phase * 1.3 + axis as f64).cos());
                }
            }
        }
        let mut frame = Frame::new(positions)?;
        frame.set_velocities(Some(velocities))?;
        frame.set_cell(Some(Cell::orthogonal(
            [edge; 3],
            [Periodicity::Periodic; 3],
        )?))?;
        frame.set_step(Some(index as i64 * 500));
        frame.set_time(Some(Time::from_ps(index as f64)?))?;
        Ok(frame)
    }
}

/// Copies of the solvated alanine dipeptide of the fixtures, 1546 atoms each.
pub fn solvated_system(fixtures: &Path, copies: usize) -> MolResult<LoadedSystem> {
    let system = load_system(
        &fixtures.join("amber/solvated.prmtop"),
        Some(&fixtures.join("amber/solvated.inpcrd")),
        &SystemLoadOptions::default(),
    )?;
    Ok(merge_systems(&vec![system; copies], &MergeOptions::default())?.0)
}
