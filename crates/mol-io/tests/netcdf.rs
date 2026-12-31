//! AMBER NetCDF files written by sander. Expected values were printed by
//! ncdump from the same files.
#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::io::Cursor;
use std::path::PathBuf;

use mol_core::{DiagnosticCode, Frame};
use mol_io::{
    AmberInpcrdReader, AmberReadOptions, AmberSystemReader, NetcdfReader, ReadStatus,
    TrajectoryReader,
};

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/amber")
        .join(name)
}

fn bytes(name: &str) -> Vec<u8> {
    std::fs::read(fixture(name)).unwrap()
}

fn open(bytes: Vec<u8>) -> NetcdfReader<Cursor<Vec<u8>>> {
    NetcdfReader::new(Cursor::new(bytes)).unwrap()
}

fn frames(mut reader: impl TrajectoryReader) -> Vec<Frame> {
    let mut frames = Vec::new();
    loop {
        let mut frame = Frame::empty();
        match reader.read_into(&mut frame).unwrap() {
            ReadStatus::Ready => frames.push(frame),
            ReadStatus::End => return frames,
            ReadStatus::Truncated => panic!("truncated"),
        }
    }
}

fn assert_close(actual: &[f64], expected: &[f64], tolerance: f64) {
    for (actual, expected) in actual.iter().zip(expected) {
        assert!(
            (actual - expected).abs() <= tolerance,
            "{actual} {expected}"
        );
    }
}

/// ncdump prints nine digits, enough to identify a float.
const PRINTED: f64 = 1e-8;

#[test]
fn reads_every_field_of_an_engine_trajectory() {
    for name in ["engine.nc", "engine-cdf5.nc"] {
        let reader = open(bytes(name));
        assert_eq!(reader.frame_count(), 3);
        assert_eq!(reader.title(), "ACE");
        assert!(reader.warnings().is_empty());
        let frames = frames(reader);
        assert_eq!(frames.len(), 3);
        let first = &frames[0];
        assert_eq!(first.particle_count(), 31);
        let nm = |values: [f64; 3]| values.map(|value| value * 0.1);
        assert_close(
            first.positions(),
            &nm([17.426_137_9, 13.417_920_1, 11.489_581_1]),
            PRINTED,
        );
        // The file asks readers to multiply velocities by 20.455.
        assert_close(
            first.velocities().unwrap(),
            &nm([0.234_851_286, -0.037_827_439_6, 0.832_671_165]).map(|value| value * 20.455),
            PRINTED * 20.455,
        );
        assert_close(
            first.forces().unwrap(),
            &[0.016_623_821_1, 1.156_312_58, -1.779_641_99].map(|value| value * 41.84),
            PRINTED * 41.84,
        );
        for (frame, time) in frames.iter().zip([5.002, 5.004, 5.006]) {
            assert!((frame.time().unwrap().as_ps() - time).abs() < 1e-6);
            assert_eq!(frame.step(), None);
            // A truncated octahedron.
            let [a, b, c] = frame.cell().unwrap().vectors;
            let length = 3.009_480_29;
            assert_close(&a, &[length, 0.0, 0.0], 1e-9);
            assert_close(
                &b,
                &[-length / 3.0, length * 8.0_f64.sqrt() / 3.0, 0.0],
                1e-7,
            );
            assert!((c.iter().map(|x| x * x).sum::<f64>().sqrt() - length).abs() < 1e-9);
        }
    }
}

#[test]
fn skipping_matches_reading() {
    let all = frames(open(bytes("engine.nc")));
    let mut reader = open(bytes("engine.nc"));
    let mut frame = Frame::empty();
    assert_eq!(reader.skip_frames(2).unwrap(), 2);
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert_eq!(frame, all[2]);
    assert_eq!(reader.skip_frames(5).unwrap(), 0);
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    assert_eq!(open(bytes("engine.nc")).skip_frames(u64::MAX).unwrap(), 3);
}

#[test]
fn restart_files_serve_as_amber_coordinates() {
    let system = AmberSystemReader::read_paths(
        fixture("ala-dipeptide.prmtop"),
        fixture("ala-dipeptide.ncrst"),
        AmberReadOptions::default(),
    )
    .unwrap();
    let frame = &system.coordinates.frame;
    assert_eq!(frame.particle_count(), 22);
    assert!(frame.cell().is_none());
    assert_close(
        frame.positions(),
        &[
            0.192_956_438_802_849_65,
            0.098_504_333_604_855_98,
            0.012_871_411_438_651_83,
        ],
        1e-15,
    );
    assert_close(
        frame.velocities().unwrap(),
        &[
            -0.596_534_824_390_259_5,
            -0.064_706_090_403_275_89,
            0.603_379_228_808_557_1,
        ]
        .map(|value| value * 2.0455),
        1e-14,
    );
    assert!((frame.time().unwrap().as_ps() - 0.03).abs() < 1e-15);

    let read = |name: &str, atoms| {
        AmberInpcrdReader::read_path(fixture(name), atoms, AmberReadOptions::default())
    };
    let error = read("ala-dipeptide.ncrst", Some(23)).unwrap_err();
    assert!(error.to_string().contains("22 atoms; expected 23"));
    assert!(read("engine.nc", None)
        .unwrap_err()
        .to_string()
        .contains("3 frames"));
}

#[test]
fn a_file_cut_inside_a_frame_is_truncated() {
    let mut data = bytes("engine.nc");
    data.truncate(data.len() - 100);
    let mut reader = open(data);
    let mut frame = Frame::empty();
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Truncated);
    let diagnostic = reader.last_diagnostic().unwrap();
    assert_eq!(diagnostic.code, DiagnosticCode::TruncatedFrame);
    assert_eq!(diagnostic.frame, Some(2));
    assert_eq!(frame, Frame::empty());
    assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
}

#[test]
fn an_unknown_record_count_is_taken_from_the_file_length() {
    let mut data = bytes("engine.nc");
    data[4..8].fill(0xFF);
    assert_eq!(frames(open(data)), frames(open(bytes("engine.nc"))));
}

/// Damaged headers must fail without panicking or allocating wildly.
#[test]
fn damaged_headers_are_rejected_or_read_safely() {
    let data = bytes("engine.nc");
    for length in 0..900 {
        let _ = NetcdfReader::new(Cursor::new(data[..length].to_vec()));
    }
    for position in 0..1200 {
        for value in [0x00, 0x7F, 0xFF] {
            let mut data = data.clone();
            data[position] = value;
            if let Ok(mut reader) = NetcdfReader::new(Cursor::new(data)) {
                let _ = reader.read_into(&mut Frame::empty());
                let _ = reader.skip_frames(3);
                let _ = reader.read_into(&mut Frame::empty());
            }
        }
    }
}

fn replace(data: &mut [u8], from: &[u8], to: &[u8]) {
    assert_eq!(from.len(), to.len());
    let position = data
        .windows(from.len())
        .position(|window| window == from)
        .unwrap();
    data[position..position + to.len()].copy_from_slice(to);
}

#[test]
fn unexpected_units_are_not_guessed() {
    let mut data = bytes("engine.nc");
    replace(
        &mut data,
        b"kilocalorie/mole/angstrom",
        b"kilojoules_/mole/angstrom",
    );
    let reader = open(data);
    assert!(reader.warnings()[0].starts_with("forces ignored"));
    let frames = frames(reader);
    assert!(frames[0].forces().is_none() && frames[0].velocities().is_some());

    let mut data = bytes("engine.nc");
    replace(&mut data, b"angstrom", b"nanomete");
    assert!(NetcdfReader::new(Cursor::new(data)).is_err());
}
