//! Statements that hold for any input, checked on random ones.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use molecular_sdk::{
    detect_format, open_trajectory, select_particles, AtomId, Cell, Frame, ParticleMetadata,
    Periodicity, ReadStatus, Selection, SelectionOptions, StructureMetadata, Time,
    TrajectoryFileWriter, TrajectoryReadOptions, TrajectoryWriteOptions, TrajectoryWriter, XyzUnit,
};

/// The splitmix64 generator.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut value = self.0;
        value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        value ^ (value >> 31)
    }

    fn below(&mut self, limit: usize) -> usize {
        (self.next() % limit as u64) as usize
    }

    fn uniform(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * (self.next() >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn vectors(&mut self, atoms: usize, size: f64) -> Vec<f64> {
        (0..3 * atoms).map(|_| self.uniform(-size, size)).collect()
    }
}

const NAMES: [(&str, &str); 6] = [
    ("N", "N"),
    ("CA", "C"),
    ("O", "O"),
    ("HB2", "H"),
    ("OXT", "O"),
    ("H1", "H"),
];
const RESIDUES: [&str; 4] = ["ALA", "HOH", "LIG", "GLY"];

fn random_atoms(random: &mut Random, atoms: usize) -> StructureMetadata {
    let mut residue = 0;
    let mut name = RESIDUES[0];
    let particles = (0..atoms)
        .map(|index| {
            if index == 0 || random.below(3) == 0 {
                residue += 1;
                name = RESIDUES[random.below(RESIDUES.len())];
            }
            let (atom, element) = NAMES[random.below(NAMES.len())];
            let mut particle = ParticleMetadata::new(atom);
            particle.element = Some(element.to_owned());
            particle.residue_name = Some(name.to_owned());
            particle.residue_number = Some(residue);
            particle.chain_id = Some("A".to_owned());
            particle.source_number = Some(index as u32 + 1);
            particle
        })
        .collect();
    StructureMetadata {
        particles,
        bonds: Vec::new(),
    }
}

/// Lengths and angles that every format can store, in the orientation all of them use.
fn random_cell(random: &mut Random) -> Cell {
    let mut length = || random.uniform(2.0, 9.0);
    let [a, b, c] = [length(), length(), length()];
    let mut tilt = |size: f64| random.uniform(-0.45, 0.45) * size;
    Cell::new(
        [[a, 0.0, 0.0], [tilt(a), b, 0.0], [tilt(a), tilt(b), c]],
        [Periodicity::Periodic; 3],
    )
    .unwrap()
}

/// Every format returns random frames within the rounding of its numbers.
#[test]
fn trajectory_formats_round_trip_random_frames() {
    let directory = tempfile::tempdir().unwrap();
    // Largest error of a coordinate in nm, half a unit of the last stored digit; for
    // binary single precision, the rounding of 20 nm.
    let single = 20.0 * f64::from(f32::EPSILON);
    let formats = [
        // Scaling and quantizing round in single precision as well.
        ("xtc", 0.0005 + 2.0 * single),
        ("trr", single),
        ("dcd", single),
        ("h5md", 0.0),
        ("gro", 0.0005 + 1.0e-12),
        ("pdb", 0.00005 + 1.0e-12),
        ("cif", 1.0e-12),
        ("xyz", 0.5e-10 + 1.0e-12),
    ];
    for seed in 0..40 {
        let mut random = Random(seed);
        let atoms = 1 + random.below(60);
        let metadata = random_atoms(&mut random, atoms);
        let frames = (0..1 + random.below(4))
            .map(|index| {
                let mut frame = Frame::new(random.vectors(atoms, 20.0)).unwrap();
                frame.set_cell(Some(random_cell(&mut random))).unwrap();
                frame.set_step(Some(index as i64 * 10));
                frame
                    .set_time(Some(Time::from_ps(index as f64 * 0.5).unwrap()))
                    .unwrap();
                frame
            })
            .collect::<Vec<_>>();
        for (extension, tolerance) in formats {
            let path = directory.path().join(format!("{seed}.{extension}"));
            let format = detect_format(Some(extension), &[]).unwrap();
            let options = TrajectoryWriteOptions {
                xyz_unit: Some(XyzUnit::Nanometre),
                ..TrajectoryWriteOptions::default()
            };
            let mut writer = TrajectoryFileWriter::create(&path, format, &options).unwrap();
            for frame in &frames {
                let mut frame = frame.clone();
                if extension == "cif" {
                    // mmCIF has one cell for the whole file.
                    frame.set_cell(frames[0].cell().copied()).unwrap();
                }
                writer
                    .write_frame_with_structure_metadata(&frame, Some(&metadata), None)
                    .unwrap_or_else(|error| panic!("{extension}, seed {seed}: {error}"));
            }
            writer.finish().unwrap();
            let options = TrajectoryReadOptions {
                xyz_unit: Some(XyzUnit::Nanometre),
                ..TrajectoryReadOptions::default()
            };
            let mut reader = open_trajectory(&path, format, &options).unwrap();
            let mut frame = Frame::empty();
            for expected in &frames {
                assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
                assert_eq!(frame.particle_count(), atoms);
                for (actual, expected) in frame.positions().iter().zip(expected.positions()) {
                    assert!(
                        (actual - expected).abs() <= tolerance,
                        "{extension}, seed {seed}: {actual} for {expected}"
                    );
                }
                if format.stored_fields().step_and_time {
                    assert_eq!(frame.step(), expected.step(), "{extension}");
                }
            }
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
            if format.stored_fields().particle_names {
                let names = reader
                    .structure_metadata()
                    .map(|read| read.particles.iter().map(|p| p.name.clone()).collect())
                    .or_else(|| reader.particle_names().map(<[String]>::to_vec))
                    .unwrap();
                let expected = metadata.particles.iter().map(|p| p.name.clone());
                assert_eq!(names, expected.collect::<Vec<_>>(), "{extension}");
            }
        }
    }
}

fn random_expression(random: &mut Random, depth: usize) -> String {
    if depth > 0 && random.below(3) > 0 {
        let left = random_expression(random, depth - 1);
        return match random.below(3) {
            0 => format!("not ({left})"),
            1 => format!("({left}) and ({})", random_expression(random, depth - 1)),
            _ => format!("({left}) or ({})", random_expression(random, depth - 1)),
        };
    }
    match random.below(7) {
        0 => format!("name {}", NAMES[random.below(NAMES.len())].0),
        1 => "name H*".to_owned(),
        2 => format!("resname {}", RESIDUES[random.below(RESIDUES.len())]),
        3 => format!("resid {}:{}", random.below(5), 5 + random.below(9)),
        4 => format!("index >= {}", random.below(40)),
        5 => "element == C".to_owned(),
        _ => "water".to_owned(),
    }
}

/// `not`, `and`, and `or` follow the rules of set algebra.
#[test]
fn selections_follow_set_algebra() {
    for seed in 0..300 {
        let mut random = Random(seed);
        let count = 1 + random.below(40);
        let atoms = random_atoms(&mut random, count);
        let select = |source: &str| -> Vec<AtomId> {
            let selection = Selection::parse(source).unwrap();
            select_particles(&selection, &atoms, SelectionOptions::default())
                .unwrap()
                .atoms
        };
        let a = random_expression(&mut random, 3);
        let b = random_expression(&mut random, 3);
        let (in_a, in_b) = (select(&a), select(&b));
        let every = select("all");
        assert_eq!(every.len(), count);
        let expect = |source: String, keep: &dyn Fn(bool, bool) -> bool| {
            let expected = every
                .iter()
                .copied()
                .filter(|atom| keep(in_a.contains(atom), in_b.contains(atom)))
                .collect::<Vec<_>>();
            assert_eq!(select(&source), expected, "seed {seed}: {source}");
        };
        expect(format!("({a}) and ({b})"), &|a, b| a && b);
        expect(format!("({a}) or ({b})"), &|a, b| a || b);
        expect(format!("not (({a}) or ({b}))"), &|a, b| !(a || b));
        expect(format!("not ({a}) and not ({b})"), &|a, b| !a && !b);
    }
}
