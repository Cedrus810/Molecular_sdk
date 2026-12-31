#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::fs::File;
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};

use mol_core::Frame;
use mol_io::{
    AltLocPolicy, MmcifReader, ParticleMetadata, PdbReader, ReadStatus, StructureMetadata,
    TrajectoryReader,
};

fn validation_directory() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../experiments/2026-12-27_mmcif-validation")
}

fn compare_particles(cif: &[ParticleMetadata], pdb: &[ParticleMetadata]) -> Result<(), String> {
    if cif.len() != pdb.len() {
        return Err(format!(
            "particle count differs: {} versus {}",
            cif.len(),
            pdb.len()
        ));
    }
    for (index, (left, right)) in cif.iter().zip(pdb).enumerate() {
        if left.name != right.name
            || left.element != right.element
            || left.residue_name != right.residue_name
            || left.residue_number != right.residue_number
            || left.insertion_code != right.insertion_code
            || left.chain_id != right.chain_id
        {
            return Err(format!(
                "particle {index} metadata differs: {left:?} versus {right:?}"
            ));
        }
    }
    Ok(())
}

fn compare_frames(left: &Frame, right: &Frame) -> Result<(), String> {
    if left.particle_count() != right.particle_count() {
        return Err(format!(
            "frame particle count differs: {} versus {}",
            left.particle_count(),
            right.particle_count()
        ));
    }
    let mut maximum = 0.0_f64;
    for (index, (actual, expected)) in left.positions().iter().zip(right.positions()).enumerate() {
        let error = (actual - expected).abs();
        maximum = maximum.max(error);
        if error > 0.000051 {
            return Err(format!(
                "coordinate component {index} differs by {error} nm (limit 0.000051 nm)"
            ));
        }
    }
    if maximum > 0.000051 {
        return Err(format!(
            "maximum coordinate error {maximum} nm exceeds the limit"
        ));
    }
    Ok(())
}

fn compare_metadata(cif: &StructureMetadata, pdb: &StructureMetadata) -> Result<(), String> {
    compare_particles(&cif.particles, &pdb.particles)
}

fn compare_files(cif_path: &Path, pdb_path: &Path) -> Result<(), String> {
    let cif_file = BufReader::new(File::open(cif_path).map_err(|error| error.to_string())?);
    let pdb_file = BufReader::new(File::open(pdb_path).map_err(|error| error.to_string())?);
    let mut cif =
        MmcifReader::new(cif_file).with_alternate_locations(AltLocPolicy::HighestOccupancy);
    let mut pdb = PdbReader::new(pdb_file).with_alternate_locations(AltLocPolicy::HighestOccupancy);
    let mut cif_frame = Frame::empty();
    let mut pdb_frame = Frame::empty();
    let mut frames = 0;
    loop {
        let cif_status = cif
            .read_into(&mut cif_frame)
            .map_err(|error| error.to_string())?;
        let pdb_status = pdb
            .read_into(&mut pdb_frame)
            .map_err(|error| error.to_string())?;
        match (cif_status, pdb_status) {
            (ReadStatus::Ready, ReadStatus::Ready) => {
                compare_metadata(
                    cif.structure_metadata().unwrap(),
                    pdb.structure_metadata().unwrap(),
                )?;
                compare_frames(&cif_frame, &pdb_frame)?;
                frames += 1;
            }
            (ReadStatus::End, ReadStatus::End) => break,
            (left, right) => {
                return Err(format!("frame status differs: {left:?} versus {right:?}"));
            }
        }
    }
    if frames == 0 {
        return Err("both files are empty".to_owned());
    }
    Ok(())
}

fn swap_atom_site_columns(input: &str, first: &str, second: &str) -> String {
    let mut lines = input.lines().map(str::to_owned).collect::<Vec<_>>();
    let first_line = lines
        .iter()
        .position(|line| line.trim_end() == first)
        .unwrap();
    let second_line = lines
        .iter()
        .position(|line| line.trim_end() == second)
        .unwrap();
    let mut start = first_line.min(second_line);
    while start > 0 && lines[start - 1].starts_with("_atom_site.") {
        start -= 1;
    }
    let mut end = first_line.max(second_line) + 1;
    while end < lines.len() && lines[end].starts_with("_atom_site.") {
        end += 1;
    }
    let first_index = first_line - start;
    let second_index = second_line - start;
    for line in lines.iter_mut().skip(end) {
        if !(line.starts_with("ATOM ") || line.starts_with("HETATM ")) {
            break;
        }
        let mut values = line.split_whitespace().collect::<Vec<_>>();
        values.swap(first_index, second_index);
        *line = values.join(" ");
    }
    lines.join("\n")
}

#[test]
#[ignore = "requires the downloaded RCSB validation corpus in experiments/2026-12-27_mmcif-validation"]
fn real_rcsb_entries_match_pdb_and_disulfides_are_counted() {
    let directory = validation_directory();
    for id in ["1UBQ", "1HSG", "4W53", "1CBN", "2PTC", "1D3Z"] {
        compare_files(
            &directory.join(format!("{id}.cif")),
            &directory.join(format!("{id}.pdb")),
        )
        .unwrap_or_else(|error| panic!("{id}: {error}"));
    }
    for (id, expected) in [("1CBN", 3), ("2PTC", 9)] {
        let mut reader = MmcifReader::new(BufReader::new(
            File::open(directory.join(format!("{id}.cif"))).unwrap(),
        ))
        .with_alternate_locations(AltLocPolicy::HighestOccupancy);
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        let disulfides = reader
            .structure_metadata()
            .unwrap()
            .bonds
            .iter()
            .filter(|bond| bond.order == mol_core::BondOrder::Single)
            .count();
        assert_eq!(disulfides, expected, "{id}");
    }
}

#[test]
#[ignore = "requires the downloaded RCSB validation corpus in experiments/2026-12-27_mmcif-validation"]
fn swapping_author_and_label_residue_columns_is_detected() {
    let directory = validation_directory();
    let original = directory.join("2PTC.cif");
    let pdb = directory.join("2PTC.pdb");
    let mut text = String::new();
    File::open(&original)
        .unwrap()
        .read_to_string(&mut text)
        .unwrap();
    let swapped =
        swap_atom_site_columns(&text, "_atom_site.auth_seq_id", "_atom_site.label_seq_id");
    let swapped_path = directory.join("2PTC.swapped.cif");
    std::fs::write(&swapped_path, swapped).unwrap();
    assert!(compare_files(&swapped_path, &pdb).is_err());
}
