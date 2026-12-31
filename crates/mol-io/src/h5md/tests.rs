use std::path::PathBuf;

use hdf5::types::FixedAscii;
use hdf5::{File, Group};
use mol_core::{BondOrder, Cell, Frame, Periodicity, Time};

use super::units::write_unit;
use super::{H5mdPrecision, H5mdReader, H5mdWriter};
use crate::{
    CanonicalParticleIds, GroReader, MetadataBond, ParticleMetadata, ReadStatus, StructureMetadata,
    TrajectoryReader, TrajectoryWriter, TrrReader,
};

fn make_frame(frame_index: usize, particles: usize, with_time: bool, with_cell: bool) -> Frame {
    let mut positions = Vec::with_capacity(particles * 3);
    for atom in 0..particles {
        positions.extend_from_slice(&[
            atom as f64 * 0.137 + frame_index as f64 * 0.01,
            -0.4 + atom as f64 * 0.071,
            0.9 - atom as f64 * 0.053,
        ]);
    }
    let mut frame = Frame::new(positions).unwrap();
    frame.set_step(Some((frame_index * 50) as i64));
    if with_time {
        frame
            .set_time(Some(Time::from_ps(frame_index as f64 * 0.1).unwrap()))
            .unwrap();
    }
    if with_cell {
        frame
            .set_cell(Some(
                Cell::new(
                    [
                        [4.0 + frame_index as f64 * 0.01, 0.1, 0.2],
                        [0.3, 4.5, 0.4],
                        [0.5, 0.6, 5.0],
                    ],
                    [Periodicity::Periodic; 3],
                )
                .unwrap(),
            ))
            .unwrap();
    }
    frame
}

fn assert_frames_equal(actual: &Frame, expected: &Frame) {
    assert_eq!(actual.particle_count(), expected.particle_count());
    assert_eq!(actual.step(), expected.step());
    assert_eq!(actual.time(), expected.time());
    assert_eq!(actual.cell(), expected.cell());
    assert_eq!(actual.velocities(), expected.velocities());
    assert_eq!(actual.forces(), expected.forces());
    for (actual, expected) in actual.positions().iter().zip(expected.positions()) {
        assert_eq!(actual, expected);
    }
}

#[test]
fn round_trips_variable_box_step_time_and_positions() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("roundtrip.h5");
    let expected = (0..4)
        .map(|index| make_frame(index, 12, true, true))
        .collect::<Vec<_>>();
    {
        let mut writer = H5mdWriter::new(&path).unwrap();
        for frame in &expected {
            writer.write_frame(frame).unwrap();
        }
        let summary = writer.finish().unwrap();
        assert_eq!(summary.frames, 4);
        assert_eq!(summary.particles, 12);
    }
    let mut reader = H5mdReader::new(&path).unwrap();
    let mut actual = Frame::empty();
    for expected in &expected {
        assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::Ready);
        assert_frames_equal(&actual, expected);
    }
    assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::End);
}

#[test]
fn round_trips_without_time_or_cell() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("minimal.h5");
    let expected = make_frame(0, 2, false, false);
    let mut writer = H5mdWriter::new(&path).unwrap();
    writer.write_frame(&expected).unwrap();
    writer.finish().unwrap();
    let mut reader = H5mdReader::new(&path).unwrap();
    let mut actual = Frame::empty();
    assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::Ready);
    assert_frames_equal(&actual, &expected);
    assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::End);
}

#[test]
fn reads_fixed_box_and_converts_units() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("fixed.h5");
    let file = File::create(&path).unwrap();
    let h5md = file.create_group("h5md").unwrap();
    let version = h5md.new_attr::<i32>().shape([2]).create("version").unwrap();
    version.write_raw(&[1, 0]).unwrap();
    let particles = file.create_group("particles").unwrap();
    let group = particles.create_group("all").unwrap();
    let position = group.create_group("position").unwrap();
    position
        .new_dataset::<i64>()
        .shape(2)
        .create("step")
        .unwrap()
        .write_raw(&[0_i64, 50])
        .unwrap();
    let time = position
        .new_dataset::<f64>()
        .shape(2)
        .create("time")
        .unwrap();
    time.write_raw(&[0.0_f64, 0.2]).unwrap();
    write_unit(&time, "ns").unwrap();
    let value = position
        .new_dataset::<f64>()
        .shape((2, 1, 3))
        .create("value")
        .unwrap();
    value
        .write_raw(&[1.0_f64, 2.0, 3.0, 4.0, 5.0, 6.0])
        .unwrap();
    write_unit(&value, "angstrom").unwrap();
    let box_group = group.create_group("box").unwrap();
    box_group
        .new_attr::<i64>()
        .create("dimension")
        .unwrap()
        .write_scalar(&3)
        .unwrap();
    write_periodic(&box_group);
    let edges = box_group
        .new_dataset::<f64>()
        .shape((3, 3))
        .create("edges")
        .unwrap();
    edges
        .write_raw(&[0.01_f64, 0.0, 0.0, 0.0, 0.02, 0.0, 0.0, 0.0, 0.03])
        .unwrap();
    write_unit(&edges, "um").unwrap();
    file.close().unwrap();

    let mut reader = H5mdReader::new(&path).unwrap();
    let mut frame = Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert_eq!(frame.step(), Some(0));
    assert_eq!(frame.time().unwrap().as_ps(), 0.0);
    assert_eq!(frame.positions(), &[0.1, 0.2, 0.30000000000000004]);
    assert_eq!(frame.cell().unwrap().vectors[0], [10.0, 0.0, 0.0]);
    assert_eq!(frame.cell().unwrap().vectors[1], [0.0, 20.0, 0.0]);
    assert_eq!(frame.cell().unwrap().vectors[2], [0.0, 0.0, 30.0]);
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert_eq!(frame.step(), Some(50));
    assert_eq!(frame.time().unwrap().as_ps(), 200.0);
    for (actual, expected) in frame.positions().iter().zip([0.4_f64, 0.5, 0.6]) {
        assert!((actual - expected).abs() < 1.0e-12);
    }
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
}

#[test]
fn rejects_unknown_units_multiple_groups_and_truncated_files() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("unknown-unit.h5");
    let file = File::create(&path).unwrap();
    let h5md = file.create_group("h5md").unwrap();
    h5md.new_attr::<i32>()
        .shape([2])
        .create("version")
        .unwrap()
        .write_raw(&[1, 0])
        .unwrap();
    let particles = file.create_group("particles").unwrap();
    let group = particles.create_group("all").unwrap();
    let position = group.create_group("position").unwrap();
    position
        .new_dataset::<i64>()
        .shape(1)
        .create("step")
        .unwrap()
        .write_raw(&[0_i64])
        .unwrap();
    let value = position
        .new_dataset::<f64>()
        .shape((1, 1, 3))
        .create("value")
        .unwrap();
    value.write_raw(&[0.0_f64; 3]).unwrap();
    write_unit(&value, "furlong").unwrap();
    file.close().unwrap();
    assert!(H5mdReader::new(&path).is_err());

    let valid = dir.path().join("valid.h5");
    let mut writer = H5mdWriter::new(&valid).unwrap();
    writer.write_frame(&make_frame(0, 2, true, true)).unwrap();
    writer.finish().unwrap();
    let bytes = std::fs::read(&valid).unwrap();
    let truncated = dir.path().join("truncated.h5");
    std::fs::write(&truncated, &bytes[..bytes.len() / 2]).unwrap();
    let mut frame = Frame::empty();
    let result = H5mdReader::new(&truncated).and_then(|mut reader| reader.read_into(&mut frame));
    assert!(result.is_err());
}

#[test]
fn writer_rejects_missing_steps_and_count_changes() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("reject.h5");
    let mut writer = H5mdWriter::new(&path).unwrap();
    let mut frame = make_frame(0, 2, true, true);
    frame.set_step(None);
    assert!(writer.write_frame(&frame).is_err());
    drop(writer);

    let path = dir.path().join("count.h5");
    let mut writer = H5mdWriter::new(&path).unwrap();
    writer.write_frame(&make_frame(0, 2, true, true)).unwrap();
    assert!(writer.write_frame(&make_frame(1, 3, true, true)).is_err());
}

#[test]
fn reader_accepts_empty_h5md_without_particles() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("empty.h5");
    let writer = H5mdWriter::new(&path).unwrap();
    writer.finish().unwrap();
    let mut reader = H5mdReader::new(&path).unwrap();
    let mut frame = Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
}

#[test]
fn reads_external_reference_fixture_with_matching_semantic_hash() {
    let bytes = include_bytes!("../../../../tests/fixtures/external.h5");
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("external.h5");
    std::fs::write(&path, bytes).unwrap();
    let mut reader = H5mdReader::new(&path).unwrap();
    let mut frame = Frame::empty();
    let mut hash = 0xcbf29ce484222325_u64;
    for index in 0..4 {
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.particle_count(), 2);
        assert_eq!(frame.step(), Some(index * 50));
        hash = hash_u64(hash, 2);
        hash = hash_u64(hash, frame.step().unwrap() as u64);
        hash = hash_double(hash, frame.time().unwrap().as_ps());
        for value in frame.cell().unwrap().vectors.iter().flatten() {
            hash = hash_double(hash, *value);
        }
        for value in frame.positions() {
            hash = hash_double(hash, *value);
        }
    }
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    assert_eq!(hash, 0x4cec8b81b0c51064);
}

fn hash_u64(mut hash: u64, value: u64) -> u64 {
    for shift in [56, 48, 40, 32, 24, 16, 8, 0] {
        hash ^= (value >> shift) & 0xff;
        hash = hash.wrapping_mul(0x100000001b3);
    }
    hash
}

fn hash_double(hash: u64, value: f64) -> u64 {
    hash_u64(hash, value.to_bits())
}

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/h5md")
        .join(name)
}

fn write_periodic(group: &Group) {
    let value = FixedAscii::<8>::from_ascii(b"periodic").unwrap();
    group
        .new_attr::<FixedAscii<8>>()
        .shape([3])
        .create("boundary")
        .unwrap()
        .write_raw(&[value; 3])
        .unwrap();
}

/// Starts a file with one empty particle group.
fn create_particles(path: &std::path::Path) -> (File, Group) {
    let file = File::create(path).unwrap();
    file.create_group("h5md")
        .unwrap()
        .new_attr::<i32>()
        .shape([2])
        .create("version")
        .unwrap()
        .write_raw(&[1, 1])
        .unwrap();
    file.create_group("particles").unwrap();
    let group = file.create_group("particles/atoms").unwrap();
    (file, group)
}

fn write_vectors(group: &Group, name: &str, frames: usize, values: &[f64], unit: &str) -> Group {
    let element = group.create_group(name).unwrap();
    let dataset = element
        .new_dataset::<f64>()
        .shape((frames, values.len() / frames / 3, 3))
        .create("value")
        .unwrap();
    dataset.write_raw(values).unwrap();
    write_unit(&dataset, unit).unwrap();
    element
}

fn write_steps(element: &Group, steps: &[i64]) {
    element
        .new_dataset::<i64>()
        .shape(steps.len())
        .create("step")
        .unwrap()
        .write_raw(steps)
        .unwrap();
}

fn read_all(reader: &mut dyn TrajectoryReader) -> Vec<Frame> {
    let mut frames = Vec::new();
    let mut frame = Frame::empty();
    while reader.read_into(&mut frame).unwrap() == ReadStatus::Ready {
        frames.push(frame.clone());
    }
    frames
}

#[test]
fn gromacs_file_matches_the_trr_and_gro_of_the_same_run() {
    let mut reader = H5mdReader::new(fixture("gromacs.h5md")).unwrap();
    let actual = read_all(&mut reader);
    let trr = std::fs::read(fixture("gromacs.trr")).unwrap();
    let expected = read_all(&mut TrrReader::new(trr.as_slice()));
    assert_eq!(actual.len(), 5);
    assert_eq!(expected.len(), 5);
    for (index, (actual, expected)) in actual.iter().zip(&expected).enumerate() {
        assert_eq!(actual.step(), expected.step());
        // TRR stores times in single precision.
        assert_eq!(
            actual.time().unwrap().as_ps() as f32,
            expected.time().unwrap().as_ps() as f32
        );
        assert_eq!(actual.positions(), expected.positions());
        assert_eq!(actual.velocities(), expected.velocities());
        assert_eq!(actual.forces(), expected.forces());
        assert_eq!(actual.forces().is_some(), index % 2 == 0);
        assert_eq!(
            actual.cell().unwrap().vectors,
            expected.cell().unwrap().vectors
        );
    }
    assert!(reader.warnings().is_empty());

    let gro = std::fs::read(fixture("gromacs.gro")).unwrap();
    let mut gro = GroReader::new(gro.as_slice());
    gro.read_into(&mut Frame::empty()).unwrap();
    let named = reader.structure_metadata().unwrap();
    let reference = gro.structure_metadata().unwrap();
    assert_eq!(named.particles.len(), 264);
    for (particle, expected) in named.particles.iter().zip(&reference.particles) {
        assert_eq!(particle.name, expected.name);
        assert_eq!(particle.residue_name, expected.residue_name);
        assert_eq!(particle.residue_number, expected.residue_number);
    }
    assert_eq!(named.particles[0].element.as_deref(), Some("N"));
    assert_eq!(named.particles[252].element.as_deref(), Some("O"));
    // Water oxygens bind the two hydrogens that follow them.
    let water = named
        .bonds
        .iter()
        .filter(|bond| bond.first >= 252)
        .map(|bond| (bond.first, bond.second))
        .collect::<Vec<_>>();
    assert_eq!(water.len(), 8);
    assert!(water.contains(&(261, 262)) && water.contains(&(261, 263)));
}

#[test]
fn mdanalysis_file_with_other_units_matches_its_own_conversion() {
    #[derive(serde::Deserialize)]
    struct Expected {
        step: i64,
        time: f64,
        #[serde(rename = "box")]
        edges: [f64; 3],
        positions: Vec<f64>,
        velocities: Vec<f64>,
        forces: Vec<f64>,
    }
    let expected: Vec<Expected> =
        serde_json::from_slice(&std::fs::read(fixture("mdanalysis.json")).unwrap()).unwrap();
    // The reference passed through single-precision arrays twice.
    let close = |actual: &[f64], expected: &[f64]| {
        assert_eq!(actual.len(), expected.len());
        for (actual, expected) in actual.iter().zip(expected) {
            let tolerance = 4.0 * f64::from(f32::EPSILON) * expected.abs().max(1.0e-30);
            assert!(
                (actual - expected).abs() <= tolerance,
                "{actual} {expected}"
            );
        }
    };
    let mut reader = H5mdReader::new(fixture("mdanalysis.h5md")).unwrap();
    let frames = read_all(&mut reader);
    assert_eq!(frames.len(), 4);
    for (frame, expected) in frames.iter().zip(&expected) {
        assert_eq!(frame.step(), Some(expected.step));
        close(&[frame.time().unwrap().as_ps()], &[expected.time]);
        close(frame.positions(), &expected.positions);
        close(frame.velocities().unwrap(), &expected.velocities);
        close(frame.forces().unwrap(), &expected.forces);
        let vectors = frame.cell().unwrap().vectors;
        close(
            &[vectors[0][0], vectors[1][1], vectors[2][2]],
            &expected.edges,
        );
    }
    assert!(reader.structure_metadata().is_none());
}

fn named_molecule() -> StructureMetadata {
    let mut first = ParticleMetadata::new("CA");
    first.element = Some("C".to_owned());
    first.residue_name = Some("ALA".to_owned());
    first.residue_number = Some(-3);
    first.insertion_code = Some('B');
    first.chain_id = Some("A".to_owned());
    first.source_number = Some(17);
    first.formal_charge = Some(-1.0);
    first.canonical = Some(CanonicalParticleIds {
        atom_id: "CA".to_owned(),
        asym_id: "C".to_owned(),
        seq_id: None,
        entity_id: "2".to_owned(),
    });
    let mut second = ParticleMetadata::new("O5'");
    second.residue_number = Some(0);
    StructureMetadata {
        particles: vec![first, second, ParticleMetadata::new("γ")],
        bonds: vec![
            MetadataBond {
                first: 0,
                second: 1,
                order: BondOrder::Double,
            },
            MetadataBond {
                first: 2,
                second: 1,
                order: BondOrder::Unknown,
            },
        ],
    }
}

#[test]
fn round_trips_names_bonds_and_sparse_velocities_and_forces() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("full.h5md");
    let metadata = named_molecule();
    let expected = (0..5)
        .map(|index| {
            let mut frame = make_frame(index, 3, true, true);
            let values = |scale: f64| (0..9).map(|value| f64::from(value) * scale).collect();
            if index != 1 {
                frame.set_velocities(Some(values(0.3))).unwrap();
            }
            if index % 2 == 1 {
                frame.set_forces(Some(values(-1.7 * index as f64))).unwrap();
            }
            frame
        })
        .collect::<Vec<_>>();
    let mut writer = H5mdWriter::new(&path).unwrap();
    for frame in &expected {
        writer
            .write_frame_with_structure_metadata(frame, Some(&metadata), None)
            .unwrap();
    }
    writer.finish().unwrap();

    let mut reader = H5mdReader::new(&path).unwrap();
    assert_eq!(reader.structure_metadata(), Some(&metadata));
    let actual = read_all(&mut reader);
    assert_eq!(actual.len(), 5);
    for (actual, expected) in actual.iter().zip(&expected) {
        assert_frames_equal(actual, expected);
    }
    assert!(reader.warnings().is_empty());

    let mut reader = H5mdReader::new(&path).unwrap();
    assert_eq!(reader.skip_frames(3).unwrap(), 3);
    let rest = read_all(&mut reader);
    assert_eq!(rest.len(), 2);
    assert_frames_equal(&rest[0], &expected[3]);
    assert_eq!(reader.skip_frames(1).unwrap(), 0);
}

#[test]
fn single_precision_rounds_values_once() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("single.h5md");
    let mut expected = make_frame(1, 4, true, true);
    expected.set_velocities(Some(vec![0.1; 12])).unwrap();
    let mut writer = H5mdWriter::new(&path)
        .unwrap()
        .with_precision(H5mdPrecision::Single);
    writer.write_frame(&expected).unwrap();
    writer.finish().unwrap();
    let frames = read_all(&mut H5mdReader::new(&path).unwrap());
    let rounded = |values: &[f64]| {
        values
            .iter()
            .map(|value| f64::from(*value as f32))
            .collect::<Vec<_>>()
    };
    assert_eq!(frames[0].positions(), rounded(expected.positions()));
    assert_eq!(frames[0].velocities().unwrap(), rounded(&[0.1; 12]));
    assert_eq!(frames[0].time(), expected.time());

    let mut huge = make_frame(2, 4, true, true);
    huge.set_forces(Some(vec![1.0e300; 12])).unwrap();
    let mut writer = H5mdWriter::new(dir.path().join("huge.h5md"))
        .unwrap()
        .with_precision(H5mdPrecision::Single);
    assert!(writer.write_frame(&huge).is_err());
}

#[test]
fn writer_rejects_identity_changes_and_ambiguous_steps() {
    let dir = tempfile::tempdir().unwrap();
    let mut metadata = named_molecule();
    let mut writer = H5mdWriter::new(dir.path().join("names.h5md")).unwrap();
    writer
        .write_frame_with_structure_metadata(&make_frame(0, 3, true, true), Some(&metadata), None)
        .unwrap();
    metadata.particles.swap(0, 1);
    assert!(writer
        .write_frame_with_structure_metadata(&make_frame(1, 3, true, true), Some(&metadata), None)
        .is_err());

    // Repeated steps are fine until velocities are missing from some frames.
    let mut writer = H5mdWriter::new(dir.path().join("steps.h5md")).unwrap();
    let mut frame = make_frame(1, 3, true, true);
    writer.write_frame(&frame).unwrap();
    writer.write_frame(&frame).unwrap();
    frame.set_velocities(Some(vec![0.0; 9])).unwrap();
    assert!(writer.write_frame(&frame).is_err());
}

#[test]
fn follows_changing_identifiers_and_fixed_step_storage() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("ids.h5");
    let (file, group) = create_particles(&path);
    // Two particles that trade places in the second frame.
    let position = write_vectors(
        &group,
        "position",
        3,
        &[
            1.0, 1.0, 1.0, 2.0, 2.0, 2.0, //
            2.1, 2.1, 2.1, 1.1, 1.1, 1.1, //
            1.2, 1.2, 1.2, 2.2, 2.2, 2.2,
        ],
        "nm",
    );
    let step = position
        .new_dataset::<i64>()
        .shape(())
        .create("step")
        .unwrap();
    step.write_scalar(&10_i64).unwrap();
    step.new_attr::<i64>()
        .create("offset")
        .unwrap()
        .write_scalar(&100_i64)
        .unwrap();
    let time = position
        .new_dataset::<f64>()
        .shape(())
        .create("time")
        .unwrap();
    time.write_scalar(&0.5_f64).unwrap();
    write_unit(&time, "fs").unwrap();
    // Forces at step 110 and at a step without positions.
    let force = write_vectors(
        &group,
        "force",
        2,
        &[
            20.0, 20.0, 20.0, 10.0, 10.0, 10.0, //
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        ],
        "kJ mol-1 nm-1",
    );
    write_steps(&force, &[110, 115]);
    let id = group.create_group("id").unwrap();
    id.new_dataset::<i64>()
        .shape((3, 2))
        .create("value")
        .unwrap()
        .write_raw(&[7_i64, 9, 9, 7, 7, 9])
        .unwrap();
    write_steps(&id, &[100, 110, 120]);
    file.close().unwrap();

    let mut reader = H5mdReader::new(&path).unwrap();
    let frames = read_all(&mut reader);
    let steps = frames.iter().map(Frame::step).collect::<Vec<_>>();
    assert_eq!(steps, [Some(100), Some(110), Some(120)]);
    assert_eq!(frames[2].time().unwrap().as_ps(), 1.0e-3);
    assert_eq!(frames[1].positions(), [1.1, 1.1, 1.1, 2.1, 2.1, 2.1]);
    assert_eq!(
        frames[1].forces().unwrap(),
        [10.0, 10.0, 10.0, 20.0, 20.0, 20.0]
    );
    assert!(frames[0].forces().is_none() && frames[2].forces().is_none());
    let warnings = reader.warnings();
    assert_eq!(warnings.len(), 1, "{warnings:?}");
    assert!(warnings[0].starts_with("1 force frame(s)"));
}

#[test]
fn reports_particle_count_mismatch_and_changing_particles() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("count.h5");
    let (file, group) = create_particles(&path);
    write_steps(&write_vectors(&group, "position", 1, &[0.0; 6], "nm"), &[0]);
    write_steps(
        &write_vectors(&group, "velocity", 1, &[0.0; 3], "nm ps-1"),
        &[0],
    );
    file.close().unwrap();
    assert!(H5mdReader::new(&path).is_err());

    let path = dir.path().join("replaced.h5");
    let (file, group) = create_particles(&path);
    write_steps(
        &write_vectors(&group, "position", 2, &[0.0; 12], "nm"),
        &[0, 1],
    );
    let id = group.create_group("id").unwrap();
    id.new_dataset::<i64>()
        .shape((2, 2))
        .create("value")
        .unwrap()
        .write_raw(&[1_i64, 2, 1, 3])
        .unwrap();
    write_steps(&id, &[0, 1]);
    file.close().unwrap();
    let mut reader = H5mdReader::new(&path).unwrap();
    let mut frame = Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert!(reader.read_into(&mut frame).is_err());
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
}

/// The HDF5 library panics on the first file and takes the text of the second for
/// UTF-8 without a check. Both come from `cargo xtask fuzz`.
#[test]
fn damaged_files_are_errors() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("damaged.h5md");
    let read = |bytes: &[u8]| {
        std::fs::write(&path, bytes).unwrap();
        let mut reader = H5mdReader::new(&path)?;
        let mut frame = Frame::empty();
        while reader.read_into(&mut frame)? == ReadStatus::Ready {}
        Ok::<(), mol_core::MolError>(())
    };
    let mut bytes = std::fs::read(fixture("gromacs.h5md")).unwrap();
    bytes[43220..43224].copy_from_slice(&128_u32.to_le_bytes());
    let error = read(&bytes).unwrap_err().to_string();
    assert!(error.contains("damaged"), "{error}");

    let mut bytes = std::fs::read(fixture("mdanalysis.h5md")).unwrap();
    let units = (0..bytes.len() - 8)
        .filter(|at| bytes[*at..].starts_with(b"Angstrom"))
        .collect::<Vec<_>>();
    assert!(!units.is_empty());
    for at in units {
        bytes[at + 2..at + 4].copy_from_slice(&[0xff, 0xfe]);
    }
    let error = read(&bytes).unwrap_err().to_string();
    assert!(error.contains("UTF-8"), "{error}");
}
