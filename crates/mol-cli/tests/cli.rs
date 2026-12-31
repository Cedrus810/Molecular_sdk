#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::fs;
use std::process::{Command, Output};

use serde_json::Value;
use tempfile::TempDir;

fn mol() -> Command {
    Command::new(env!("CARGO_BIN_EXE_mol"))
}

fn write_fixture(dir: &TempDir) -> std::path::PathBuf {
    let path = dir.path().join("five.xyz");
    let mut text = String::new();
    for frame in 0..5 {
        text.push_str(&format!("1\nframe {frame}\nC {}.0 0 0\n", frame as f64));
    }
    fs::write(&path, text).unwrap();
    path
}

fn stdout_json(output: &Output) -> Value {
    serde_json::from_slice(&output.stdout).unwrap()
}

fn fixture(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures")
        .join(name)
}

#[test]
fn inspect_emits_json_and_counts_frames() {
    let dir = tempfile::tempdir().unwrap();
    let input = write_fixture(&dir);
    let output = mol()
        .arg("inspect")
        .arg(&input)
        .args(["--xyz-unit", "angstrom", "--json"])
        .output()
        .unwrap();
    assert!(output.status.success());
    let json = stdout_json(&output);
    assert_eq!(json["command"], "inspect");
    assert_eq!(json["frames"], 5);
    assert_eq!(json["particles"], 1);
    assert_eq!(json["format"], "xyz");
}

#[test]
fn validate_reports_success_and_failure_exit_codes() {
    let dir = tempfile::tempdir().unwrap();
    let input = write_fixture(&dir);
    let valid = mol()
        .arg("validate")
        .arg(&input)
        .args(["--xyz-unit", "angstrom", "--json"])
        .output()
        .unwrap();
    assert!(valid.status.success());
    assert_eq!(stdout_json(&valid)["valid"], true);

    let truncated = dir.path().join("truncated.xyz");
    fs::write(&truncated, b"2\nshort\nC 0 0 0\n").unwrap();
    let invalid = mol()
        .arg("validate")
        .arg(&truncated)
        .args(["--xyz-unit", "angstrom", "--json"])
        .output()
        .unwrap();
    assert_eq!(invalid.status.code(), Some(3));
    let json = stdout_json(&invalid);
    assert_eq!(json["valid"], false);
    assert_eq!(json["diagnostics"][0]["code"], "truncated_frame");
}

#[test]
fn slice_selects_left_closed_right_open_range_and_writes_report() {
    let dir = tempfile::tempdir().unwrap();
    let input = write_fixture(&dir);
    let output_path = dir.path().join("selected.xyz");
    let report_path = dir.path().join("slice.json");
    let output = mol()
        .arg("slice")
        .arg(&input)
        .args(["--frames", "0:5:2", "--xyz-unit", "angstrom", "--json"])
        .arg("--output")
        .arg(&output_path)
        .arg("--report")
        .arg(&report_path)
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(stdout_json(&output)["frames"], 3);
    let report: Value = serde_json::from_slice(&fs::read(&report_path).unwrap()).unwrap();
    assert_eq!(report["frames"], 3);
    assert_eq!(report["frame_selection"], "0:5:2");
    let text = fs::read_to_string(&output_path).unwrap();
    assert!(text.contains("frame 0"));
    assert!(text.contains("frame 2"));
    assert!(text.contains("frame 4"));
    assert!(!text.contains("frame 1"));
}

#[test]
fn refuses_to_overwrite_and_rejects_same_input_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = write_fixture(&dir);
    let output_path = dir.path().join("existing.xyz");
    fs::write(&output_path, b"keep me").unwrap();
    let overwrite = mol()
        .arg("convert")
        .arg(&input)
        .arg("--output")
        .arg(&output_path)
        .args(["--xyz-unit", "angstrom"])
        .output()
        .unwrap();
    assert_eq!(overwrite.status.code(), Some(5));
    assert_eq!(fs::read(&output_path).unwrap(), b"keep me");

    let same = mol()
        .arg("convert")
        .arg(&input)
        .arg("--output")
        .arg(&input)
        .args(["--xyz-unit", "angstrom"])
        .output()
        .unwrap();
    assert_eq!(same.status.code(), Some(2));
}

#[test]
fn requires_explicit_unit_and_rejects_unimplemented_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = write_fixture(&dir);
    let missing_unit = mol().arg("inspect").arg(&input).output().unwrap();
    assert_eq!(missing_unit.status.code(), Some(2));

    let unsupported = mol()
        .arg("convert")
        .arg(&input)
        .arg("--output")
        .arg(dir.path().join("out.h5"))
        .args(["--xyz-unit", "angstrom"])
        .output()
        .unwrap();
    assert_eq!(unsupported.status.code(), Some(4));
    assert!(!dir.path().join("out.h5").exists());
}

#[test]
fn truncated_input_does_not_commit_partial_output() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("truncated.xyz");
    fs::write(&input, b"2\nshort\nC 0 0 0\n").unwrap();
    let output_path = dir.path().join("partial.xyz");
    let output = mol()
        .arg("convert")
        .arg(&input)
        .arg("--output")
        .arg(&output_path)
        .args(["--xyz-unit", "angstrom"])
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
    assert!(!output_path.exists());
    let leftovers = fs::read_dir(dir.path())
        .unwrap()
        .filter(|entry| {
            entry
                .as_ref()
                .unwrap()
                .file_name()
                .to_string_lossy()
                .ends_with(".tmp")
        })
        .count();
    assert_eq!(leftovers, 0);
}

#[test]
fn slice_stops_before_a_later_truncated_frame() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("later-truncated.xyz");
    fs::write(&input, b"1\nfirst\nC 0 0 0\n2\ntruncated\nC 0 0 0\n").unwrap();
    let output_path = dir.path().join("first.xyz");
    let output = mol()
        .arg("slice")
        .arg(&input)
        .args(["--frames", "0:1", "--xyz-unit", "angstrom"])
        .arg("--output")
        .arg(&output_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(stdout_json(&output)["frames"], 1);
}

#[test]
fn inspects_pdb_and_gro_without_xyz_unit() {
    let pdb = mol()
        .arg("inspect")
        .arg(fixture("model.pdb"))
        .arg("--json")
        .output()
        .unwrap();
    assert!(pdb.status.success(), "{:?}", pdb.stderr);
    let pdb = stdout_json(&pdb);
    assert_eq!(pdb["format"], "pdb");
    assert_eq!(pdb["frames"], 2);
    assert_eq!(pdb["particles"], 2);

    let gro = mol()
        .arg("inspect")
        .arg(fixture("box.gro"))
        .arg("--json")
        .output()
        .unwrap();
    assert!(gro.status.success(), "{:?}", gro.stderr);
    let gro = stdout_json(&gro);
    assert_eq!(gro["format"], "gro");
    assert_eq!(gro["frames"], 1);
    assert_eq!(gro["particles"], 12);
}

#[test]
fn inspects_and_converts_mmcif_without_xyz_unit() {
    let inspected = mol()
        .arg("inspect")
        .arg(fixture("mmcif/1ubq.cif"))
        .arg("--json")
        .output()
        .unwrap();
    assert!(inspected.status.success(), "{:?}", inspected.stderr);
    let json = stdout_json(&inspected);
    assert_eq!(json["format"], "mmcif");
    assert_eq!(json["frames"], 1);
    assert_eq!(json["particles"], 660);

    let dir = tempfile::tempdir().unwrap();
    let output_path = dir.path().join("roundtrip.cif");
    let converted = mol()
        .arg("convert")
        .arg(fixture("mmcif/1ubq.cif"))
        .arg("--output")
        .arg(&output_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(converted.status.success(), "{:?}", converted.stderr);
    assert_eq!(stdout_json(&converted)["frames"], 1);
    let roundtrip = mol()
        .arg("inspect")
        .arg(&output_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(roundtrip.status.success(), "{:?}", roundtrip.stderr);
    assert_eq!(stdout_json(&roundtrip)["particles"], 660);
}

#[test]
fn converts_pdb_to_gro_and_slices_models() {
    let dir = tempfile::tempdir().unwrap();
    let output_path = dir.path().join("converted.gro");
    let report_path = dir.path().join("convert.json");
    let output = mol()
        .arg("convert")
        .arg(fixture("model.pdb"))
        .arg("--output")
        .arg(&output_path)
        .arg("--report")
        .arg(&report_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(stdout_json(&output)["frames"], 2);
    let report: Value = serde_json::from_slice(&fs::read(&report_path).unwrap()).unwrap();
    assert!(report["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .any(|warning| { warning.as_str().unwrap().contains("chain identifiers") }));

    let sliced_path = dir.path().join("second.pdb");
    let sliced = mol()
        .arg("slice")
        .arg(fixture("model.pdb"))
        .args(["--frames", "1:2:1"])
        .arg("--output")
        .arg(&sliced_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(sliced.status.success(), "{:?}", sliced.stderr);
    assert_eq!(stdout_json(&sliced)["frames"], 1);
    let inspected = mol()
        .arg("inspect")
        .arg(&sliced_path)
        .arg("--json")
        .output()
        .unwrap();
    assert_eq!(stdout_json(&inspected)["frames"], 1);
}

#[test]
fn rejects_gro_velocities_when_converting_to_pdb_without_committing_output() {
    let dir = tempfile::tempdir().unwrap();
    let output_path = dir.path().join("invalid.pdb");
    let output = mol()
        .arg("convert")
        .arg(fixture("box.gro"))
        .arg("--output")
        .arg(&output_path)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4));
    assert!(!output_path.exists());
}

#[test]
fn converts_xyz_to_pdb_with_explicit_unit_and_generated_metadata() {
    let dir = tempfile::tempdir().unwrap();
    let input = write_fixture(&dir);
    let output_path = dir.path().join("generated.pdb");
    let output = mol()
        .arg("convert")
        .arg(&input)
        .args(["--xyz-unit", "angstrom"])
        .arg("--output")
        .arg(&output_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    let json = stdout_json(&output);
    assert_eq!(json["frames"], 5);
    assert!(json["warnings"].as_array().unwrap().iter().any(|warning| {
        warning
            .as_str()
            .unwrap()
            .contains("generated from particle order")
    }));
    let inspected = mol()
        .arg("inspect")
        .arg(&output_path)
        .arg("--json")
        .output()
        .unwrap();
    assert_eq!(stdout_json(&inspected)["frames"], 5);
}

#[test]
fn inspects_and_validates_xtc_without_xyz_unit() {
    let inspected = mol()
        .arg("inspect")
        .arg(fixture("run.xtc"))
        .arg("--json")
        .output()
        .unwrap();
    assert!(inspected.status.success(), "{:?}", inspected.stderr);
    let json = stdout_json(&inspected);
    assert_eq!(json["format"], "xtc");
    assert_eq!(json["frames"], 100);
    assert_eq!(json["particles"], 12);
    assert_eq!(json["capabilities"]["compression"], true);

    let validated = mol()
        .arg("validate")
        .arg(fixture("run.xtc"))
        .arg("--structure")
        .arg(fixture("box.gro"))
        .arg("--json")
        .output()
        .unwrap();
    assert!(validated.status.success(), "{:?}", validated.stderr);
    let json = stdout_json(&validated);
    assert_eq!(json["valid"], true);
    assert_eq!(json["frames"], 100);
    assert!(json["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .any(|warning| warning.as_str().unwrap().contains("only particle count")));
}

#[test]
fn slices_xtc_and_reports_quantization_precision() {
    let dir = tempfile::tempdir().unwrap();
    let output_path = dir.path().join("sample.xtc");
    let report_path = dir.path().join("slice.json");
    let output = mol()
        .arg("slice")
        .arg(fixture("run.xtc"))
        .args(["--frames", "0:100:10", "--xtc-precision", "1000"])
        .arg("--output")
        .arg(&output_path)
        .arg("--report")
        .arg(&report_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    let json = stdout_json(&output);
    assert_eq!(json["frames"], 10);
    assert_eq!(json["xtc_precision"], 1000.0);
    assert_eq!(json["backend"], "rust-xdr");
    let report: Value = serde_json::from_slice(&fs::read(&report_path).unwrap()).unwrap();
    assert_eq!(report["frame_selection"], "0:100:10");
    assert_eq!(report["xtc_precision"], 1000.0);
    let inspected = mol()
        .arg("inspect")
        .arg(&output_path)
        .arg("--json")
        .output()
        .unwrap();
    assert_eq!(stdout_json(&inspected)["frames"], 10);
}

#[test]
fn rejects_lossy_xtc_conversions_without_required_data() {
    let dir = tempfile::tempdir().unwrap();
    let xyz_output = dir.path().join("no-identity.xyz");
    let no_identity = mol()
        .arg("convert")
        .arg(fixture("run.xtc"))
        .args(["--xyz-unit", "angstrom"])
        .arg("--output")
        .arg(&xyz_output)
        .output()
        .unwrap();
    assert_eq!(no_identity.status.code(), Some(4));
    assert!(!xyz_output.exists());

    let xtc_output = dir.path().join("bad-precision.xtc");
    let bad_precision = mol()
        .arg("convert")
        .arg(fixture("run.xtc"))
        .args(["--xtc-precision", "0"])
        .arg("--output")
        .arg(&xtc_output)
        .output()
        .unwrap();
    assert_eq!(bad_precision.status.code(), Some(2));
    assert!(!xtc_output.exists());

    let input = write_fixture(&dir);
    let no_time = mol()
        .arg("convert")
        .arg(&input)
        .args(["--xyz-unit", "angstrom"])
        .arg("--output")
        .arg(dir.path().join("no-time.xtc"))
        .output()
        .unwrap();
    assert_eq!(no_time.status.code(), Some(4));
    assert!(!dir.path().join("no-time.xtc").exists());
}

#[test]
fn validate_reports_truncated_xtc() {
    let dir = tempfile::tempdir().unwrap();
    let bytes = fs::read(fixture("run.xtc")).unwrap();
    let truncated = dir.path().join("truncated.xtc");
    fs::write(&truncated, &bytes[..bytes.len() - 1]).unwrap();
    let output = mol()
        .arg("validate")
        .arg(&truncated)
        .arg("--json")
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
    let json = stdout_json(&output);
    assert_eq!(json["valid"], false);
    assert_eq!(json["diagnostics"][0]["code"], "truncated_frame");
}

#[test]
fn inspects_and_validates_h5md_without_xyz_unit() {
    let inspected = mol()
        .arg("inspect")
        .arg(fixture("external.h5"))
        .arg("--json")
        .output()
        .unwrap();
    assert!(inspected.status.success(), "{:?}", inspected.stderr);
    let json = stdout_json(&inspected);
    assert_eq!(json["format"], "h5md");
    assert_eq!(json["frames"], 4);
    assert_eq!(json["particles"], 2);
    assert_eq!(json["capabilities"]["compression"], true);

    let validated = mol()
        .arg("validate")
        .arg(fixture("external.h5"))
        .arg("--structure")
        .arg(fixture("model.pdb"))
        .arg("--json")
        .output()
        .unwrap();
    assert!(validated.status.success(), "{:?}", validated.stderr);
    let json = stdout_json(&validated);
    assert_eq!(json["valid"], true);
    assert_eq!(json["frames"], 4);
}

#[test]
fn slices_xtc_to_h5md_and_round_trips_to_xtc() {
    let dir = tempfile::tempdir().unwrap();
    let h5_path = dir.path().join("sample.h5");
    let report_path = dir.path().join("slice.json");
    let sliced = mol()
        .arg("slice")
        .arg(fixture("run.xtc"))
        .args(["--frames", "0:100:10"])
        .arg("--output")
        .arg(&h5_path)
        .arg("--report")
        .arg(&report_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(sliced.status.success(), "{:?}", sliced.stderr);
    let json = stdout_json(&sliced);
    assert_eq!(json["frames"], 10);
    assert_eq!(json["backend"], "rust-hdf5");
    let report: Value = serde_json::from_slice(&fs::read(&report_path).unwrap()).unwrap();
    assert_eq!(report["frame_selection"], "0:100:10");
    assert_eq!(report["output_format"], "h5md");

    let inspected = mol()
        .arg("inspect")
        .arg(&h5_path)
        .arg("--json")
        .output()
        .unwrap();
    assert_eq!(stdout_json(&inspected)["frames"], 10);

    let xtc_path = dir.path().join("roundtrip.xtc");
    let converted = mol()
        .arg("convert")
        .arg(&h5_path)
        .args(["--xtc-precision", "1000"])
        .arg("--output")
        .arg(&xtc_path)
        .arg("--json")
        .output()
        .unwrap();
    assert!(converted.status.success(), "{:?}", converted.stderr);
    assert_eq!(stdout_json(&converted)["frames"], 10);
    let inspected = mol()
        .arg("inspect")
        .arg(&xtc_path)
        .arg("--json")
        .output()
        .unwrap();
    assert_eq!(stdout_json(&inspected)["frames"], 10);
}

#[test]
fn rejects_h5md_conversions_without_required_data() {
    let dir = tempfile::tempdir().unwrap();
    let no_step = dir.path().join("no-step.h5");
    let input = write_fixture(&dir);
    let output = mol()
        .arg("convert")
        .arg(&input)
        .args(["--xyz-unit", "angstrom"])
        .arg("--output")
        .arg(&no_step)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4));
    assert!(!no_step.exists());

    let no_names = dir.path().join("no-names.xyz");
    let output = mol()
        .arg("convert")
        .arg(fixture("external.h5"))
        .args(["--xyz-unit", "angstrom"])
        .arg("--output")
        .arg(&no_names)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4));
    assert!(!no_names.exists());
}

#[test]
fn validate_reports_truncated_h5md() {
    let dir = tempfile::tempdir().unwrap();
    let bytes = fs::read(fixture("external.h5")).unwrap();
    let truncated = dir.path().join("truncated.h5");
    fs::write(&truncated, &bytes[..bytes.len() / 2]).unwrap();
    let output = mol()
        .arg("validate")
        .arg(&truncated)
        .arg("--json")
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(3));
    let json = stdout_json(&output);
    assert_eq!(json["valid"], false);
}

#[test]
fn altloc_choice_is_required_and_recorded_in_the_report() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("alt.pdb");
    fs::write(
        &input,
        concat!(
            "CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1           1\n",
            "ATOM      1  CA ASER A  -3       1.000   0.000   0.000  0.30  0.00           C\n",
            "ATOM      2  CA BSER A  -3       2.000   0.000   0.000  0.70  0.00           C\n",
            "END\n",
        ),
    )
    .unwrap();
    let output = dir.path().join("out.gro");
    let run = |extra: &[&str]| {
        mol()
            .arg("convert")
            .arg(&input)
            .arg("-o")
            .arg(&output)
            .arg("--json")
            .args(extra)
            .output()
            .unwrap()
    };
    assert!(!run(&[]).status.success());
    assert!(!output.exists());
    assert_eq!(run(&["--altloc", "AB"]).status.code(), Some(2));

    let converted = run(&["--altloc", "highest"]);
    assert!(converted.status.success());
    let report = stdout_json(&converted);
    assert_eq!(report["particles"], 1);
    assert!(report["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .any(|warning| warning.as_str().unwrap().contains("residue -3 kept B")));
    assert!(fs::read_to_string(&output).unwrap().contains("   -3SER"));
}

#[test]
fn converts_amber_system_to_openmm_with_separate_coordinates() {
    let dir = tempfile::tempdir().unwrap();
    let xml = dir.path().join("alanine.xml");
    let gro = dir.path().join("alanine.gro");
    let report = dir.path().join("convert.json");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/ala-dipeptide.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/ala-dipeptide.inpcrd"))
        .arg("--output")
        .arg(&xml)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--allow-loss")
        .arg("structural-metadata,bond-orders,dihedral-kind")
        .arg("--report")
        .arg(&report)
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(xml.exists());
    assert!(gro.exists());
    let json = stdout_json(&output);
    assert_eq!(json["input_format"], "amber_prmtop");
    assert_eq!(json["output_format"], "openmm_system_xml");
    assert_eq!(json["particles"], 22);
    assert_eq!(json["frames"], 1);
    assert_eq!(json["plan"]["execution_ready"], true);
    assert!(json["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .any(|warning| warning.as_str().unwrap().contains("dummy 2 nm box")));
    let report_json: Value = serde_json::from_slice(&fs::read(&report).unwrap()).unwrap();
    assert_eq!(report_json["plan"]["execution_ready"], true);
    assert!(report_json["plan"]["losses"]
        .as_array()
        .unwrap()
        .iter()
        .all(|loss| loss["approved"] == true));
}

#[test]
fn converts_amber_hydrogen_bonds_to_openmm_constraints() {
    let dir = tempfile::tempdir().unwrap();
    let xml = dir.path().join("constrained.xml");
    let gro = dir.path().join("constrained.gro");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/ala-dipeptide.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/ala-dipeptide.inpcrd"))
        .arg("--output")
        .arg(&xml)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--allow-loss")
        .arg("structural-metadata,bond-orders,dihedral-kind")
        .arg("--constraints")
        .arg("h-bonds")
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    let text = fs::read_to_string(&xml).unwrap();
    assert!(text.contains("<Constraint "), "{text}");
    let json = stdout_json(&output);
    assert!(json["warnings"].as_array().unwrap().iter().any(|warning| {
        warning
            .as_str()
            .unwrap()
            .contains("into explicit constraints")
    }));
}

#[test]
fn blocked_system_conversion_writes_no_files() {
    let dir = tempfile::tempdir().unwrap();
    let xml = dir.path().join("blocked.xml");
    let gro = dir.path().join("blocked.gro");
    let report = dir.path().join("blocked.json");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/ala-dipeptide.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/ala-dipeptide.inpcrd"))
        .arg("--output")
        .arg(&xml)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--report")
        .arg(&report)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("--allow-loss"));
    assert!(stderr.contains("structural-metadata"));
    assert!(stderr.contains("bond-orders"));
    assert!(stderr.contains("dihedral-kind"));
    assert!(!xml.exists());
    assert!(!gro.exists());
    assert!(!report.exists());
}

#[test]
fn failed_second_system_output_does_not_commit_the_first() {
    let dir = tempfile::tempdir().unwrap();
    let xml = dir.path().join("alanine.xml");
    let gro = dir.path().join("missing").join("alanine.gro");
    let report = dir.path().join("convert.json");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/ala-dipeptide.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/ala-dipeptide.inpcrd"))
        .arg("--output")
        .arg(&xml)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--allow-loss")
        .arg("structural-metadata,bond-orders,dihedral-kind")
        .arg("--report")
        .arg(&report)
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(5));
    assert!(!xml.exists());
    assert!(!gro.exists());
    assert!(!report.exists());
}

#[test]
fn converts_amber_system_to_gromacs_with_mdp() {
    let dir = tempfile::tempdir().unwrap();
    let top = dir.path().join("solvated.top");
    let gro = dir.path().join("solvated.gro");
    let mdp = dir.path().join("solvated.mdp");
    let report = dir.path().join("convert.json");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/solvated.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/solvated.inpcrd"))
        .arg("--output")
        .arg(&top)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--output-mdp")
        .arg(&mdp)
        .arg("--gromacs-method")
        .arg("cutoff")
        .arg("--cutoff-nm")
        .arg("0.9")
        .arg("--allow-loss")
        .arg("bond-orders")
        .arg("--report")
        .arg(&report)
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(top.exists());
    assert!(gro.exists());
    assert!(mdp.exists());
    let json = stdout_json(&output);
    assert_eq!(json["output_format"], "gromacs_topology");
    assert_eq!(json["particles"], 1546);
    assert_eq!(json["plan"]["execution_ready"], true);
    assert!(json["output_mdp"]
        .as_str()
        .unwrap()
        .ends_with("solvated.mdp"));
    assert!(json["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .any(|warning| warning.as_str().unwrap().contains("rounded")));
}

#[test]
fn converts_charmm_psf_system_to_gromacs_with_parameters() {
    let dir = tempfile::tempdir().unwrap();
    let top = dir.path().join("charmm.top");
    let gro = dir.path().join("charmm.gro");
    let mdp = dir.path().join("charmm.mdp");
    let report = dir.path().join("convert.json");
    let output = mol()
        .arg("convert")
        .arg(fixture("charmm/chain.psf"))
        .arg("--coordinates")
        .arg(fixture("charmm/chain.crd"))
        .arg("--parameters")
        .arg(fixture("charmm/chain.prm"))
        .arg("--output")
        .arg(&top)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--output-mdp")
        .arg(&mdp)
        .arg("--gromacs-method")
        .arg("cutoff")
        .arg("--cutoff-nm")
        .arg("1.0")
        .arg("--allow-loss")
        .arg("bond-orders")
        .arg("--report")
        .arg(&report)
        .arg("--json")
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(top.exists());
    assert!(gro.exists());
    assert!(mdp.exists());
    let json = stdout_json(&output);
    assert_eq!(json["input_format"], "charmm_psf");
    assert_eq!(json["output_format"], "gromacs_topology");
    assert_eq!(json["particles"], 4);
    assert_eq!(json["plan"]["execution_ready"], true);
    assert_eq!(json["plan"]["summary"]["urey_bradley_terms"], 1);
    assert_eq!(json["plan"]["summary"]["improper_harmonic_terms"], 1);
}

#[test]
fn charmm_cell_comes_from_the_option_or_the_coordinates() {
    let dir = tempfile::tempdir().unwrap();
    let convert = |coordinates: &std::path::Path, name: &str, extra: &[&str]| {
        let xml = dir.path().join(name);
        let output = mol()
            .arg("convert")
            .arg(fixture("charmm/salt-bridge.psf"))
            .arg("--coordinates")
            .arg(coordinates)
            .arg("--parameters")
            .arg(fixture("charmm/salt-bridge.prm"))
            .arg("--output")
            .arg(&xml)
            .arg("--output-coordinates")
            .arg(dir.path().join(format!("{name}.gro")))
            .args([
                "--allow-loss",
                "structural-metadata,bond-orders,dihedral-kind",
                "--json",
            ])
            .args(extra)
            .output()
            .unwrap();
        (output, xml)
    };
    let pme = ["--openmm-method", "pme", "--cutoff-nm", "1.0"];
    let crd = fixture("charmm/salt-bridge.crd");
    let (output, from_option) = convert(
        &crd,
        "option.xml",
        &[&pme[..], &["--box-nm", "4,4.5,5"]].concat(),
    );
    assert!(output.status.success(), "{output:?}");
    let text = fs::read_to_string(&from_option).unwrap();
    assert!(text.contains(r#"<A x="4" y="0" z="0"/>"#), "{text:.600}");
    assert!(text.contains(r#"<C x="0" y="0" z="5"/>"#));

    // The GRO written above carries the same cell and the names of the PSF.
    let gro = dir.path().join("option.xml.gro");
    let (output, from_gro) = convert(&gro, "gro.xml", &pme);
    assert!(output.status.success(), "{output:?}");
    assert!(!stdout_json(&output)["warnings"]
        .to_string()
        .contains("differ from the PSF"));
    assert_eq!(fs::read_to_string(from_gro).unwrap(), text);

    // AMBER output keeps the cell as well; IFBOX 3 is a general triclinic box.
    let prmtop = dir.path().join("cell.prmtop");
    let output = mol()
        .arg("convert")
        .arg(fixture("charmm/salt-bridge.psf"))
        .arg("--coordinates")
        .arg(&crd)
        .arg("--parameters")
        .arg(fixture("charmm/salt-bridge.prm"))
        .args(["--box-nm", "4,4.5,5,80,95,70", "-o"])
        .arg(&prmtop)
        .arg("--output-coordinates")
        .arg(dir.path().join("cell.inpcrd"))
        .args([
            "--allow-loss",
            "run-settings,structural-metadata,bond-orders",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let text = fs::read_to_string(&prmtop).unwrap();
    assert!(text.contains("%FLAG BOX_DIMENSIONS"));
    assert!(text.contains("  9.50000000E+01  4.00000000E+01  4.50000000E+01  5.00000000E+01"));

    // Without a cell PME is impossible, and other formats keep their own cell.
    let (output, _) = convert(&crd, "none.xml", &pme);
    assert!(!output.status.success());
    let (output, _) = convert(&crd, "bad.xml", &["--box-nm", "4,4"]);
    assert_eq!(output.status.code(), Some(2));
}

#[test]
fn blocked_gromacs_conversion_writes_no_files() {
    let dir = tempfile::tempdir().unwrap();
    let top = dir.path().join("blocked.top");
    let gro = dir.path().join("blocked.gro");
    let mdp = dir.path().join("blocked.mdp");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/solvated.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/solvated.inpcrd"))
        .arg("--output")
        .arg(&top)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--output-mdp")
        .arg(&mdp)
        .arg("--gromacs-method")
        .arg("cutoff")
        .arg("--cutoff-nm")
        .arg("0.9")
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(4));
    assert!(!top.exists());
    assert!(!gro.exists());
    assert!(!mdp.exists());
}

#[test]
fn failed_third_system_output_does_not_commit_the_others() {
    let dir = tempfile::tempdir().unwrap();
    let top = dir.path().join("solvated.top");
    let gro = dir.path().join("solvated.gro");
    let mdp = dir.path().join("missing").join("solvated.mdp");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/solvated.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/solvated.inpcrd"))
        .arg("--output")
        .arg(&top)
        .arg("--output-coordinates")
        .arg(&gro)
        .arg("--output-mdp")
        .arg(&mdp)
        .arg("--gromacs-method")
        .arg("cutoff")
        .arg("--cutoff-nm")
        .arg("0.9")
        .arg("--allow-loss")
        .arg("bond-orders")
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(5));
    assert!(!top.exists());
    assert!(!gro.exists());
    assert!(!mdp.exists());
}

#[test]
fn rejects_unknown_loss_kind_before_writing() {
    let dir = tempfile::tempdir().unwrap();
    let xml = dir.path().join("invalid.xml");
    let output = mol()
        .arg("convert")
        .arg(fixture("amber/ala-dipeptide.prmtop"))
        .arg("--coordinates")
        .arg(fixture("amber/ala-dipeptide.inpcrd"))
        .arg("--output")
        .arg(&xml)
        .arg("--allow-loss")
        .arg("not-a-loss")
        .output()
        .unwrap();
    assert_eq!(output.status.code(), Some(2));
    assert!(!xml.exists());
}

fn run(arguments: &[&str], paths: &[&std::path::Path]) -> Output {
    let mut command = mol();
    let mut paths = paths.iter();
    for argument in arguments {
        if *argument == "@" {
            command.arg(paths.next().unwrap());
        } else {
            command.arg(argument);
        }
    }
    command.output().unwrap()
}

fn stderr(output: &Output) -> String {
    String::from_utf8_lossy(&output.stderr).into_owned()
}

#[test]
fn reads_engine_trr_and_dcd_files() {
    let trr = run(&["inspect", "@", "--json"], &[&fixture("engine.trr")]);
    let json = stdout_json(&trr);
    assert_eq!(json["format"], "trr");
    assert_eq!(json["frames"], 4);
    assert_eq!(json["particles"], 8);
    assert!(json["warnings"][0].as_str().unwrap().contains("skipped 3"));
    let dcd = run(&["validate", "@", "--json"], &[&fixture("engine.dcd")]);
    let json = stdout_json(&dcd);
    assert_eq!(json["format"], "dcd");
    assert_eq!(json["frames"], 4);
    assert_eq!(json["particles"], 50);
    assert_eq!(json["valid"], true);
}

#[test]
fn trr_velocities_are_kept_or_dropped_only_on_request() {
    let dir = tempfile::tempdir().unwrap();
    let input = fixture("engine.trr");
    let copy = dir.path().join("copy.trr");
    let output = run(&["convert", "@", "-o", "@", "--json"], &[&input, &copy]);
    assert!(output.status.success(), "{}", stderr(&output));
    let fields = stdout_json(&output)["field_handling"].clone();
    for name in ["velocities", "forces", "step_and_time"] {
        assert!(fields
            .as_array()
            .unwrap()
            .iter()
            .any(|item| item["field"] == name && item["action"] == "preserved"));
    }

    for extension in ["xtc", "dcd"] {
        let target = dir.path().join("out").with_extension(extension);
        let refused = run(&["convert", "@", "-o", "@"], &[&input, &target]);
        assert_eq!(refused.status.code(), Some(4));
        assert!(stderr(&refused).contains("--drop velocities"));
        assert!(!target.exists());
        let output = run(
            &["convert", "@", "-o", "@", "--drop", "velocities,forces"],
            &[&input, &target],
        );
        assert!(output.status.success(), "{}", stderr(&output));
        let back = stdout_json(&run(&["inspect", "@", "--json"], &[&target]));
        assert_eq!(back["frames"], 4);
    }
}

#[test]
fn select_uses_the_names_of_the_input_file() {
    let dir = tempfile::tempdir().unwrap();
    let output_path = dir.path().join("oxygen.xyz");
    let report = dir.path().join("report.json");
    let output = run(
        &[
            "slice",
            "@",
            "--select",
            "name O",
            "--xyz-unit",
            "angstrom",
            "-o",
            "@",
            "--report",
            "@",
            "--json",
        ],
        &[&fixture("tiny.xyz"), &output_path, &report],
    );
    assert!(output.status.success(), "{}", stderr(&output));
    let json = stdout_json(&output);
    assert_eq!(json["selection"]["expression"], "name O");
    assert!(json["selection"].get("atom_indexes").is_none());
    let count = json["particles"].as_u64().unwrap();
    assert!(count > 0 && count < json["selection"]["source_atoms"].as_u64().unwrap());
    let text = fs::read_to_string(&output_path).unwrap();
    assert_eq!(text.lines().next().unwrap().trim(), count.to_string());
    assert!(text.lines().nth(2).unwrap().starts_with('O'));
    let saved: Value = serde_json::from_slice(&fs::read(&report).unwrap()).unwrap();
    assert_eq!(
        saved["selection"]["atom_indexes"].as_array().unwrap().len() as u64,
        count
    );
}

#[test]
fn a_structure_file_names_the_atoms_of_a_binary_trajectory() {
    let dir = tempfile::tempdir().unwrap();
    let (trajectory, structure) = (fixture("run.xtc"), fixture("box.gro"));
    let selected = dir.path().join("selected.gro");
    let unnamed = run(
        &["slice", "@", "--select", "index 0:2", "-o", "@"],
        &[&trajectory, &selected],
    );
    assert_eq!(unnamed.status.code(), Some(2));
    assert!(stderr(&unnamed).contains("--structure"));

    let output = run(
        &[
            "slice",
            "@",
            "--structure",
            "@",
            "--select",
            "index 2:4 7",
            "--frames",
            "10:30:10",
            "-o",
            "@",
            "--json",
        ],
        &[&trajectory, &structure, &selected],
    );
    assert!(output.status.success(), "{}", stderr(&output));
    let json = stdout_json(&output);
    assert_eq!(
        (&json["frames"], &json["particles"]),
        (&2.into(), &4.into())
    );
    let source = fs::read_to_string(&structure).unwrap();
    let written = fs::read_to_string(&selected).unwrap();
    for (line, atom) in written.lines().skip(2).zip([2, 3, 4, 7]) {
        assert_eq!(line[..15], source.lines().nth(atom + 2).unwrap()[..15]);
    }

    let mismatch = run(
        &["convert", "@", "--structure", "@", "-o", "@"],
        &[
            &trajectory,
            &fixture("model.pdb"),
            &dir.path().join("bad.gro"),
        ],
    );
    assert_eq!(mismatch.status.code(), Some(3));
}

#[test]
fn invalid_selections_write_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let output_path = dir.path().join("none.gro");
    for (expression, code) in [("bogus", 2), ("name ==", 2), ("none", 2)] {
        let output = run(
            &["slice", "@", "--select", expression, "-o", "@"],
            &[&fixture("box.gro"), &output_path],
        );
        assert_eq!(output.status.code(), Some(code), "{expression}");
    }
    let nothing = run(
        &["slice", "@", "-o", "@"],
        &[&fixture("box.gro"), &output_path],
    );
    assert_eq!(nothing.status.code(), Some(2));
    assert_eq!(fs::read_dir(dir.path()).unwrap().count(), 0);
}

#[test]
fn systems_are_sliced_and_merged_back_without_changes() {
    let dir = tempfile::tempdir().unwrap();
    let at = |name: &str| dir.path().join(name);
    let (topology, coordinates) = (
        fixture("amber/solvated.prmtop"),
        fixture("amber/solvated.inpcrd"),
    );
    for (name, expression, atoms) in [("solute", "protein", 22), ("water", "water", 1524)] {
        let output = run(
            &[
                "slice",
                "@",
                "--coordinates",
                "@",
                "--select",
                expression,
                "-o",
                "@",
                "--output-coordinates",
                "@",
                "--json",
            ],
            &[
                &topology,
                &coordinates,
                &at(&format!("{name}.prmtop")),
                &at(&format!("{name}.inpcrd")),
            ],
        );
        assert!(output.status.success(), "{}", stderr(&output));
        let json = stdout_json(&output);
        assert_eq!(json["particles"], atoms);
        assert_eq!(json["selection"]["dropped"]["pairwise_atoms"], 1546 - atoms);
    }
    let output = run(
        &[
            "merge",
            "@",
            "@",
            "--coordinates",
            "@",
            "--coordinates",
            "@",
            "-o",
            "@",
            "--output-coordinates",
            "@",
            "--json",
        ],
        &[
            &at("solute.prmtop"),
            &at("water.prmtop"),
            &at("solute.inpcrd"),
            &at("water.inpcrd"),
            &at("merged.prmtop"),
            &at("merged.inpcrd"),
        ],
    );
    assert!(output.status.success(), "{}", stderr(&output));
    let merge = stdout_json(&output)["merge"].clone();
    assert_eq!(merge["cross_interactions"]["atom_pairs"], 22 * 1524);
    assert_eq!(merge["origins"][1]["first_atom"], 22);
    let values = |path: &std::path::Path| {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .skip(2)
            .flat_map(str::split_whitespace)
            .map(|value| value.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let (before, after) = (values(&coordinates), values(&at("merged.inpcrd")));
    assert_eq!(before.len(), after.len());
    assert!(before
        .iter()
        .zip(&after)
        .all(|(left, right)| (left - right).abs() <= 1.0e-7));
}

#[test]
fn cutting_bonds_and_conflicting_cells_need_explicit_flags() {
    let dir = tempfile::tempdir().unwrap();
    let at = |name: &str| dir.path().join(name);
    let alanine = (
        fixture("amber/ala-dipeptide.prmtop"),
        fixture("amber/ala-dipeptide.inpcrd"),
    );
    let slice = [
        "slice",
        "@",
        "--coordinates",
        "@",
        "--select",
        "resname ALA",
        "-o",
        "@",
        "--output-coordinates",
        "@",
        "--drop-crossing-terms",
    ];
    let paths = [
        alanine.0.as_path(),
        &alanine.1,
        &at("a.prmtop"),
        &at("a.inpcrd"),
    ];
    let refused = run(&slice[..slice.len() - 1], &paths);
    assert_eq!(refused.status.code(), Some(3));
    assert!(stderr(&refused).contains("--drop-crossing-terms"));
    assert!(!at("a.prmtop").exists());
    let output = run(&slice, &paths);
    assert!(output.status.success(), "{}", stderr(&output));

    let merge = [
        "merge",
        "@",
        "@",
        "--coordinates",
        "@",
        "--coordinates",
        "@",
        "-o",
        "@",
        "--output-coordinates",
        "@",
        "--use-first",
        "cell,settings,time",
    ];
    let (chain, chain_coordinates) = (fixture("amber/chain.prmtop"), fixture("amber/chain.inpcrd"));
    let paths = [
        alanine.0.as_path(),
        &chain,
        &alanine.1,
        &chain_coordinates,
        &at("m.prmtop"),
        &at("m.inpcrd"),
    ];
    let refused = run(&merge[..merge.len() - 2], &paths);
    assert_eq!(refused.status.code(), Some(3));
    assert!(stderr(&refused).contains("--use-first"));
    let output = run(&merge, &paths);
    assert!(output.status.success(), "{}", stderr(&output));
    let missing = run(
        &["merge", "@", "@", "--coordinates", "@", "-o", "@"],
        &[&alanine.0, &chain, &alanine.1, &at("x.prmtop")],
    );
    assert_eq!(missing.status.code(), Some(2));
}

/// One water without bonds, as a PDB file gives it.
#[test]
fn parameterize_assigns_a_force_field_and_records_its_choices() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("water.pdb");
    fs::write(
        &input,
        concat!(
            "ATOM      1  O   HOH A   7       0.000   0.000   0.000  1.00  0.00           O\n",
            "ATOM      2  H1  HOH A   7       0.957   0.000   0.000  1.00  0.00           H\n",
            "ATOM      3  H2  HOH A   7      -0.240   0.927   0.000  1.00  0.00           H\n",
            "END\n",
        ),
    )
    .unwrap();
    let force_field = dir.path().join("water.xml");
    fs::write(
        &force_field,
        r#"<ForceField>
<AtomTypes><Type name="ow" class="OW" element="O" mass="16"/><Type name="hw" class="HW" element="H" mass="1"/></AtomTypes>
<Residues><Residue name="WAT">
 <Atom name="O" type="ow" charge="-0.8"/><Atom name="H1" type="hw" charge="0.4"/><Atom name="H2" type="hw" charge="0.4"/>
 <Bond from="0" to="1"/><Bond from="0" to="2"/>
</Residue></Residues>
<HarmonicBondForce><Bond class1="OW" class2="HW" length="0.1" k="1000"/></HarmonicBondForce>
<HarmonicAngleForce><Angle class1="HW" class2="OW" class3="HW" angle="1.5707963267948966" k="100"/></HarmonicAngleForce>
<NonbondedForce coulomb14scale="1" lj14scale="1"><UseAttributeFromResidue name="charge"/>
 <Atom class="OW" sigma="0.3" epsilon="0.6"/><Atom class="HW" sigma="1" epsilon="0"/></NonbondedForce>
</ForceField>"#,
    )
    .unwrap();
    let run = |name: &str, extra: &[&str]| {
        let output = dir.path().join(name);
        let assignment = dir.path().join(format!("{name}.json"));
        let result = mol()
            .arg("parameterize")
            .arg(&input)
            .arg("--forcefield")
            .arg(&force_field)
            .arg("-o")
            .arg(&output)
            .arg("--assignment")
            .arg(&assignment)
            .args([
                "--allow-loss",
                "structural-metadata,bond-orders,dihedral-kind,run-settings,coordinates",
                "--json",
            ])
            .args(extra)
            .output()
            .unwrap();
        (result, output, assignment)
    };
    let (result, output, assignment) = run("rigid.xml", &["--constraints", "h-bonds"]);
    assert!(result.status.success(), "{}", stderr(&result));
    assert_eq!(stdout_json(&result)["input_format"], "force_field");
    let assignment: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(assignment).unwrap()).unwrap();
    assert_eq!(assignment["residues"][0]["template"], "WAT");
    assert_eq!(assignment["atoms"][2]["atom_type"], "hw");
    // Both bonds and the angle turn into three constraints.
    let text = fs::read_to_string(output).unwrap();
    assert_eq!(text.matches("<Constraint ").count(), 3);
    let last = text.rsplit("<Constraint ").next().unwrap();
    let distance = last
        .split("d=\"")
        .nth(1)
        .unwrap()
        .split('"')
        .next()
        .unwrap();
    assert!((distance.parse::<f64>().unwrap() - 0.02_f64.sqrt()).abs() < 1.0e-12);
    assert!(!text.contains("<Angle "));

    let (result, output, _) = run("flexible.xml", &["--template", "A:7=WAT"]);
    assert!(result.status.success(), "{}", stderr(&result));
    let text = fs::read_to_string(output).unwrap();
    assert_eq!(text.matches("<Constraint ").count(), 0);
    assert!(text.contains("<Angle "));

    // A MOL2 file with one molecule works the same way.
    let molecule = dir.path().join("water.mol2");
    fs::write(
        &molecule,
        "@<TRIPOS>MOLECULE\nwater\n3 2 1\nSMALL\nNO_CHARGES\n\n\n@<TRIPOS>ATOM\n1 O 0 0 0 O.3 1 LIG\n2 HA 0.957 0 0 H 1 LIG\n3 HB -0.24 0.927 0 H 1 LIG\n@<TRIPOS>BOND\n1 1 2 1\n2 1 3 1\n",
    )
    .unwrap();
    let from_molecule = mol()
        .arg("parameterize")
        .arg(&molecule)
        .arg("--forcefield")
        .arg(&force_field)
        .arg("-o")
        .arg(dir.path().join("molecule.xml"))
        .args([
            "--allow-loss",
            "structural-metadata,bond-orders,run-settings,coordinates",
        ])
        .output()
        .unwrap();
    assert!(from_molecule.status.success(), "{}", stderr(&from_molecule));

    let (result, output, assignment) = run("wrong.xml", &["--template", "8=WAT"]);
    assert_eq!(result.status.code(), Some(2));
    let (unbonded, ..) = run("unbonded.xml", &["--bonds", "input"]);
    assert!(
        stderr(&unbonded).contains("0 bond(s) inside"),
        "{}",
        stderr(&unbonded)
    );
    assert!(!output.exists() && !assignment.exists());
}

/// Ethanol from an SDF file with the charges of a MOL2 file.
#[test]
fn parameterize_matches_chemical_environments() {
    let dir = tempfile::tempdir().unwrap();
    let library = fs::read_to_string(fixture("smirnoff/molecules.sdf")).unwrap();
    let record = library.split_inclusive("$$$$\n").next().unwrap();
    let (block, _) = record.split_once(">  <atom.dprop").unwrap();
    let input = dir.path().join("ethanol.sdf");
    fs::write(&input, format!("{block}$$$$\n")).unwrap();
    let charges = dir.path().join("ethanol.mol2");
    let write_charges = |elements: [&str; 9]| {
        let atoms = elements
            .iter()
            .zip([-0.1, 0.1, -0.6, 0.1, 0.0, 0.0, 0.05, 0.05, 0.4])
            .enumerate()
            .map(|(index, (element, charge))| {
                format!(
                    "{} {element}{index} 0 0 0 {element} 1 LIG {charge}\n",
                    index + 1
                )
            })
            .collect::<String>();
        let text = format!(
            "@<TRIPOS>MOLECULE\nethanol\n9 0 1\nSMALL\nUSER_CHARGES\n\n\n@<TRIPOS>ATOM\n{atoms}"
        );
        fs::write(&charges, text).unwrap();
    };
    write_charges(["C", "C", "O", "H", "H", "H", "H", "H", "H"]);
    let force_field = fixture("smirnoff/openff-2.2.1.offxml");
    let output = dir.path().join("system.xml");
    let assignment = dir.path().join("assignment.json");
    let run = |extra: &[&std::ffi::OsStr]| {
        mol()
            .arg("parameterize")
            .arg(&input)
            .arg("--forcefield")
            .arg(&force_field)
            .arg("-o")
            .arg(&output)
            .arg("--assignment")
            .arg(&assignment)
            .args([
                "--allow-loss",
                "structural-metadata,bond-orders,formal-charges,dihedral-kind,run-settings,coordinates",
            ])
            .args(extra)
            .output()
            .unwrap()
    };
    let option = std::ffi::OsStr::new("--charges");

    let without = run(&[]);
    assert_eq!(without.status.code(), Some(3));
    assert!(
        stderr(&without).contains("no partial charge"),
        "{}",
        stderr(&without)
    );
    let with_template = run(&["--template".as_ref(), "1=WAT".as_ref()]);
    assert_eq!(with_template.status.code(), Some(2));
    assert!(!output.exists() && !assignment.exists());

    let result = run(&[option, charges.as_os_str()]);
    assert!(result.status.success(), "{}", stderr(&result));
    let text = fs::read_to_string(&output).unwrap();
    // Six bonds to hydrogen are constrained and leave two harmonic ones.
    assert_eq!(text.matches("<Constraint ").count(), 6);
    assert_eq!(text.matches("<Bond ").count(), 2);
    let assignment: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&assignment).unwrap()).unwrap();
    assert_eq!(assignment["atoms"][2]["atom_type"], "n19");
    assert_eq!(assignment["atoms"][2]["charge_e"], -0.6);

    // AMBER has no place for formal charges either; approving that is enough.
    let prmtop = dir.path().join("system.prmtop");
    let result = mol()
        .arg("parameterize")
        .arg(&input)
        .arg("--forcefield")
        .arg(&force_field)
        .arg(option)
        .arg(&charges)
        .arg("-o")
        .arg(&prmtop)
        .arg("--output-coordinates")
        .arg(dir.path().join("system.inpcrd"))
        .args([
            "--allow-loss",
            "structural-metadata,bond-orders,formal-charges,constraints,unknown-run-settings,run-settings",
        ])
        .output()
        .unwrap();
    assert!(result.status.success(), "{}", stderr(&result));

    fs::remove_file(&output).unwrap();
    fs::remove_file(dir.path().join("assignment.json")).unwrap();
    write_charges(["C", "O", "C", "H", "H", "H", "H", "H", "H"]);
    let swapped = run(&[option, charges.as_os_str()]);
    assert_eq!(swapped.status.code(), Some(3));
    assert!(
        stderr(&swapped).contains("the same order"),
        "{}",
        stderr(&swapped)
    );
}

#[test]
fn molecule_files_convert_only_with_consent_to_losses() {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("molecules.mol2");
    let run = |input: &std::path::Path, output: &std::path::Path, extra: &[&str]| {
        mol()
            .arg("convert")
            .arg(input)
            .arg("-o")
            .arg(output)
            .args(extra)
            .output()
            .unwrap()
    };
    let input = fixture("chem/molecules.sdf");
    let refused = run(&input, &output, &[]);
    assert_eq!(refused.status.code(), Some(4));
    assert!(
        stderr(&refused).contains("--drop chemistry"),
        "{}",
        stderr(&refused)
    );
    assert!(!output.exists());

    let converted = run(&input, &output, &["--drop", "chemistry", "--json"]);
    assert!(converted.status.success(), "{}", stderr(&converted));
    let report = stdout_json(&converted);
    assert_eq!(report["frames"], 10);
    assert_eq!(report["output_format"], "mol2");
    assert!(report["field_handling"]
        .as_array()
        .unwrap()
        .iter()
        .any(|entry| {
            entry["field"] == "isotopes" && entry["detail"] == "record 4 (deuterated methanol)"
        }));

    let inspected = mol()
        .arg("inspect")
        .arg(&output)
        .arg("--json")
        .output()
        .unwrap();
    let molecules = &stdout_json(&inspected)["molecules"];
    assert_eq!(molecules.as_array().unwrap().len(), 10);
    assert_eq!(molecules[9]["formal_charge"], -2.0);
    let pdb = dir.path().join("molecules.pdb");
    assert_eq!(run(&input, &pdb, &[]).status.code(), Some(4));
}

/// The MDP file switches the restraints on; `grompp` would want `-r` as well.
#[test]
fn position_restraints_need_reference_coordinates_in_and_out() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name);
    let topology = r#"[ defaults ]
1 2 no 1 1
[ atomtypes ]
A 12.0 0.0 A 0.3 0.5
[ moleculetype ]
MOL 1
[ atoms ]
1 A 1 MOL C 1 0.0 12.0
#ifdef POSRES
[ position_restraints ]
1 1 1000 1000 1000
#endif
[ system ]
atom
[ molecules ]
MOL 1
"#;
    fs::write(path("atom.top"), topology).unwrap();
    let gro = |x: f64| {
        format!("atom\n    1\n    1MOL      C    1{x:8.3}   1.000   1.000\n   3.00000   3.00000   3.00000\n")
    };
    fs::write(path("atom.gro"), gro(1.0)).unwrap();
    fs::write(path("held.gro"), gro(1.25)).unwrap();
    let settings = "pbc = xyz\ncoulombtype = Cut-off\nrcoulomb = 1.0\nrvdw = 1.0\n";
    fs::write(path("free.mdp"), settings).unwrap();
    fs::write(path("held.mdp"), format!("define = -DPOSRES\n{settings}")).unwrap();
    let run = |mdp: &str, extra: &[(&str, &str)]| {
        let mut command = mol();
        command.arg("convert").arg(path("atom.top"));
        for (option, name) in [
            ("-o", "out.top"),
            ("--output-coordinates", "out.gro"),
            ("--output-mdp", "out.mdp"),
            ("--coordinates", "atom.gro"),
            ("--mdp", mdp),
        ]
        .iter()
        .chain(extra)
        {
            command.arg(option).arg(path(name));
        }
        command.output().unwrap()
    };
    let without = run("held.mdp", &[]);
    assert_eq!(without.status.code(), Some(3));
    let text = stderr(&without);
    assert!(text.contains("--restraint-coordinates"), "{text}");

    let reference = ("--restraint-coordinates", "held.gro");
    let without = run("held.mdp", &[reference]);
    let text = stderr(&without);
    assert!(text.contains("--output-restraint-coordinates"), "{text}");
    let output = ("--output-restraint-coordinates", "out-held.gro");
    let unused = run("free.mdp", &[reference, output]);
    assert!(!unused.status.success());
    assert!(!path("out.top").exists() && !path("out-held.gro").exists());

    let held = run("held.mdp", &[reference, output]);
    assert!(held.status.success(), "{}", stderr(&held));
    let written = fs::read_to_string(path("out.top")).unwrap();
    assert!(written.contains("[ position_restraints ]\n1 1 1000"));
    assert!(fs::read_to_string(path("out.gro"))
        .unwrap()
        .contains("1.000   1.000"));
    assert!(fs::read_to_string(path("out-held.gro"))
        .unwrap()
        .contains("1.250   1.000"));
}

#[test]
fn h5md_keeps_names_velocities_and_forces() {
    let dir = tempfile::tempdir().unwrap();
    let convert = |input: &std::path::Path, output: &std::path::Path, extra: &[&str]| {
        let output = mol()
            .arg("convert")
            .arg(input)
            .arg("-o")
            .arg(output)
            .arg("--json")
            .args(extra)
            .output()
            .unwrap();
        assert!(output.status.success(), "{output:?}");
        stdout_json(&output)
    };
    let action = |report: &Value, name: &str| {
        report["field_handling"]
            .as_array()
            .unwrap()
            .iter()
            .find(|field| field["field"] == name)
            .unwrap()["action"]
            .clone()
    };
    // Protein atoms of a GROMACS file, selected by the names it stores.
    let part = dir.path().join("part.h5md");
    let report = convert(
        &fixture("h5md/gromacs.h5md"),
        &part,
        &["--select", "protein"],
    );
    assert_eq!(report["particles"], 252);
    for name in [
        "particle_names",
        "structured_metadata",
        "velocities",
        "forces",
    ] {
        assert_eq!(action(&report, name), "preserved", "{name}");
    }
    let trr = dir.path().join("part.trr");
    let report = convert(&part, &trr, &[]);
    assert_eq!(report["frames"], 5);
    assert_eq!(action(&report, "forces"), "preserved");

    // The first frame as text shows the names that travelled along.
    let gro = dir.path().join("part.gro");
    let sliced = mol()
        .arg("slice")
        .arg(&part)
        .args(["--frames", "4:5", "--drop", "forces", "-o"])
        .arg(&gro)
        .output()
        .unwrap();
    assert!(sliced.status.success(), "{sliced:?}");
    let expected = fs::read_to_string(fixture("h5md/gromacs.gro")).unwrap();
    let actual = fs::read_to_string(&gro).unwrap();
    // Columns up to the atom number; the last frame is the final structure.
    let atoms = |text: &str| {
        text.lines()
            .skip(2)
            .take(252)
            .map(|line| line[..44].to_owned())
            .collect::<Vec<_>>()
    };
    assert_eq!(atoms(&actual), atoms(&expected));

    let unnamed = dir.path().join("run.h5");
    let report = convert(
        &fixture("run.xtc"),
        &unnamed,
        &["--h5md-precision", "single"],
    );
    assert_eq!(action(&report, "particle_names"), "dropped");
    let report = convert(&unnamed, &dir.path().join("run.trr"), &[]);
    assert!(report["warnings"][0]
        .as_str()
        .unwrap()
        .contains("no atom identities"));
}

/// Two bonded atoms that drift over the boundary of a 10 angstrom cell.
const DRIFTING: &str = "\
CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1           1
MODEL        1
ATOM      1  C   LIG A   1       9.400   5.000   5.000  1.00  0.00           C
ATOM      2  O   LIG A   1       0.400   5.000   5.000  1.00  0.00           O
ENDMDL
MODEL        2
ATOM      1  C   LIG A   1       0.400   5.000   5.000  1.00  0.00           C
ATOM      2  O   LIG A   1       1.400   5.000   5.000  1.00  0.00           O
ENDMDL
END
";

/// The x coordinates of every frame of an XYZ file, in angstrom.
fn x_coordinates(path: &std::path::Path) -> Vec<Vec<f64>> {
    let text = fs::read_to_string(path).unwrap();
    let lines = text.lines().collect::<Vec<_>>();
    lines
        .chunks(4)
        .map(|frame| {
            frame[2..]
                .iter()
                .map(|line| line.split_whitespace().nth(1).unwrap().parse().unwrap())
                .collect()
        })
        .collect()
}

#[test]
fn transform_repairs_unwraps_centers_and_wraps() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("drift.pdb");
    fs::write(&input, DRIFTING).unwrap();
    for (name, options, expected) in [
        ("whole", &["--whole"][..], [[9.4, 10.4], [0.4, 1.4]]),
        (
            "unwrap",
            &["--whole", "--unwrap"],
            [[9.4, 10.4], [10.4, 11.4]],
        ),
        // Without whole molecules the first frame stays as it is.
        ("jumps", &["--unwrap"], [[9.4, 0.4], [10.4, 1.4]]),
        ("wrap", &["--wrap"], [[9.4, 10.4], [0.4, 1.4]]),
        (
            "center",
            &["--whole", "--center", "name C"],
            [[5.0, 6.0], [5.0, 6.0]],
        ),
        (
            "center-wrap",
            &["--center", "name O", "--wrap"],
            [[4.0, 5.0], [4.0, 5.0]],
        ),
    ] {
        let output = dir.path().join(format!("{name}.xyz"));
        let result = mol()
            .arg("transform")
            .arg(&input)
            .arg("-o")
            .arg(&output)
            .args(["--xyz-unit", "angstrom", "--json"])
            .args(options)
            .output()
            .unwrap();
        assert!(result.status.success(), "{name}: {}", stderr(&result));
        let geometry = &stdout_json(&result)["geometry"];
        let whole = options.contains(&"--whole") || options.contains(&"--wrap");
        assert_eq!(geometry["bonds_from_distances"], u64::from(whole), "{name}");
        assert_eq!(geometry["repaired_frames"], u64::from(whole), "{name}");
        for (frame, expected) in x_coordinates(&output).iter().zip(expected) {
            for (actual, expected) in frame.iter().zip(expected) {
                assert!((actual - expected).abs() < 1.0e-9, "{name}: {frame:?}");
            }
        }
    }
    // Frames that are not written still carry the jumps.
    let output = dir.path().join("second.xyz");
    let result = mol()
        .arg("transform")
        .arg(&input)
        .arg("-o")
        .arg(&output)
        .args(["--xyz-unit", "angstrom", "--whole", "--unwrap"])
        .args(["--frames", "1:2", "--select", "name O"])
        .output()
        .unwrap();
    assert!(result.status.success(), "{}", stderr(&result));
    let text = fs::read_to_string(&output).unwrap();
    let x = text.lines().nth(2).unwrap().split_whitespace().nth(1);
    assert!((x.unwrap().parse::<f64>().unwrap() - 11.4).abs() < 1.0e-9);
}

/// Three atoms, and the same atoms turned by 90 degrees about z and shifted.
const TURNED: &str = "\
start
    3
    1LIG      C    1   0.000   0.000   0.000  1.0000  0.0000  0.0000
    1LIG      N    2   0.100   0.000   0.000  0.0000  1.0000  0.0000
    1LIG      O    3   0.000   0.200   0.000  0.0000  0.0000  1.0000
   3.00000   3.00000   3.00000
turned
    3
    1LIG      C    1   1.000   1.000   1.000  1.0000  0.0000  0.0000
    1LIG      N    2   1.000   1.100   1.000  0.0000  1.0000  0.0000
    1LIG      O    3   0.800   1.000   1.300  0.0000  0.0000  1.0000
   3.00000   3.00000   3.00000
";

#[test]
fn transform_and_rmsd_fit_to_a_reference() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("turned.gro");
    fs::write(&input, TURNED.replace("1.300", "1.000")).unwrap();
    let output = dir.path().join("fitted.gro");
    let result = mol()
        .arg("transform")
        .arg(&input)
        .arg("-o")
        .arg(&output)
        .args(["--fit", "all", "--json"])
        .output()
        .unwrap();
    assert!(result.status.success(), "{}", stderr(&result));
    let cell = stdout_json(&result)["field_handling"]
        .as_array()
        .unwrap()
        .iter()
        .find(|field| field["field"] == "cell")
        .unwrap()["action"]
        .clone();
    assert_eq!(cell, "dropped");
    let text = fs::read_to_string(&output).unwrap();
    let second = text.lines().skip(6).collect::<Vec<_>>();
    // Turning back by 90 degrees takes x to -y, for velocities as well.
    let numbers = |line: &str| {
        line[20..]
            .split_whitespace()
            .map(|value| value.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    assert_eq!(numbers(second[2]), [0.0, 0.0, 0.0, 0.0, -1.0, 0.0]);
    assert_eq!(numbers(second[3]), [0.1, 0.0, 0.0, 1.0, 0.0, 0.0]);
    assert_eq!(numbers(second[4]), [0.0, 0.2, 0.0, 0.0, 0.0, 1.0]);
    assert_eq!(second[5].trim(), "0.000   0.000   0.000");

    let input = dir.path().join("bent.gro");
    fs::write(&input, TURNED).unwrap();
    let report = dir.path().join("rmsd.json");
    let values = |options: &[&str]| {
        let result = mol()
            .arg("rmsd")
            .arg(&input)
            .arg("--json")
            .args(options)
            .output()
            .unwrap();
        assert!(result.status.success(), "{}", stderr(&result));
        stdout_json(&result)["values"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value["rmsd_nm"].as_f64().unwrap())
            .collect::<Vec<_>>()
    };
    // One atom left its place by 0.3 nm along z after the turn and the shift.
    let moved = values(&["--no-fit", "--select", "name O"]);
    let distance = (0.8_f64.powi(2) + 0.8_f64.powi(2) + 1.3_f64.powi(2)).sqrt();
    assert!(moved[0] == 0.0 && (moved[1] - distance).abs() < 1.0e-6);
    let fitted = values(&["--report", report.to_str().unwrap()]);
    assert!(fitted[0] < 1.0e-6 && fitted[1] > 0.01 && fitted[1] < 0.3);
    let saved: Value = serde_json::from_slice(&fs::read(&report).unwrap()).unwrap();
    assert_eq!(saved["atoms"], 3);
}

#[test]
fn transform_takes_names_bonds_and_masses_from_a_system() {
    let dir = tempfile::tempdir().unwrap();
    let input = fixture("gromacs/solvated.gro");
    let output = dir.path().join("wrapped.pdb");
    let result = mol()
        .arg("transform")
        .arg(&input)
        .arg("--structure")
        .arg(fixture("gromacs/solvated.top"))
        .arg("-o")
        .arg(&output)
        .args(["--wrap", "--mass-weighted", "--json"])
        .output()
        .unwrap();
    assert!(result.status.success(), "{}", stderr(&result));
    let json = stdout_json(&result);
    assert_eq!(json["particles"], 1107);
    assert_eq!(json["geometry"]["bonds_from_distances"], 0);
    assert!(fs::read_to_string(&output).unwrap().contains("\nCONECT"));
}

#[test]
fn geometric_operations_reject_what_they_cannot_do() {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("out.xtc");
    let xtc = fixture("run.xtc");
    let trr = fixture("engine.trr");
    for (input, options, message) in [
        (&xtc, &[][..], "transform requires"),
        (&xtc, &["--whole"], "add --structure"),
        (&xtc, &["--fit", "name CA"], "add --structure"),
        (&xtc, &["--fit", "all", "--mass-weighted"], "masses"),
        (&xtc, &["--unwrap", "--wrap"], "cannot be used with"),
    ] {
        let result = mol()
            .arg("transform")
            .arg(input)
            .arg("-o")
            .arg(&output)
            .args(options)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(2), "{options:?}");
        assert!(stderr(&result).contains(message), "{}", stderr(&result));
        assert!(!output.exists());
    }
    let result = mol()
        .arg("rmsd")
        .arg(&xtc)
        .arg("--reference")
        .arg(&trr)
        .output()
        .unwrap();
    assert_eq!(result.status.code(), Some(3));
}

#[test]
fn dihedral_tables_go_in_and_out_as_files() {
    let dir = tempfile::tempdir().unwrap();
    let path = |name: &str| dir.path().join(name);
    let topology = "[ defaults ]\n1 2 no 1 1\n[ atomtypes ]\nA 12.0 0.0 A 0.3 0.5\n\
        [ moleculetype ]\nMOL 3\n[ atoms ]\n1 A 1 MOL A1 1 0 12\n2 A 1 MOL A2 1 0 12\n\
        3 A 1 MOL A3 1 0 12\n4 A 1 MOL A4 1 0 12\n[ bonds ]\n1 2 1 0.15 1000\n\
        2 3 1 0.15 1000\n3 4 1 0.15 1000\n[ dihedrals ]\n1 2 3 4 8 5 2.5\n\
        [ system ]\nchain\n[ molecules ]\nMOL 1\n";
    fs::write(path("chain.top"), topology).unwrap();
    fs::write(path("table_d5.xvg"), "-180 0 1\n0 2 -1\n180 0 1\n").unwrap();
    fs::write(
        path("chain.gro"),
        "chain\n    4\n    1MOL     A1    1   0.100   0.000   0.000\n\
         \u{20}   1MOL     A2    2   0.000   0.000   0.000\n\
         \u{20}   1MOL     A3    3   0.000   0.150   0.000\n\
         \u{20}   1MOL     A4    4   0.050   0.200   0.100\n   3.0 3.0 3.0\n",
    )
    .unwrap();
    fs::write(
        path("run.mdp"),
        "pbc = xyz\ncoulombtype = Reaction-Field\nepsilon-rf = 78.3\nrcoulomb = 1.0\nrvdw = 1.0\n\
         vdw-modifier = None\ncoulomb-modifier = None\n",
    )
    .unwrap();
    let run = |output: &str, extra: &[(&str, &str)]| {
        let mut command = mol();
        command.arg("convert").arg(path("chain.top"));
        for (option, name) in [
            ("-o", output),
            ("--coordinates", "chain.gro"),
            ("--mdp", "run.mdp"),
            ("--output-coordinates", "out.gro"),
        ]
        .iter()
        .chain(extra)
        {
            command.arg(option).arg(path(name));
        }
        command
            .args([
                "--allow-loss",
                "structural-metadata,bond-orders,run-settings",
            ])
            .output()
            .unwrap()
    };
    let table = ("--table", "table_d5.xvg");
    let mdp = ("--output-mdp", "out.mdp");
    let without = run("out.top", &[mdp]);
    assert!(stderr(&without).contains("--table"), "{}", stderr(&without));
    let without = run("out.top", &[mdp, table]);
    assert!(stderr(&without).contains("--output-tables"));
    assert!(!path("out.top").exists() && !path("out.gro").exists());
    let written = run("out.top", &[mdp, table, ("--output-tables", "out")]);
    assert!(written.status.success(), "{}", stderr(&written));
    assert!(fs::read_to_string(path("out.top"))
        .unwrap()
        .contains("1 2 3 4 8 0 2.5"));
    assert!(fs::read_to_string(path("out_d0.xvg"))
        .unwrap()
        .contains("\n0 2 -1\n"));

    fs::remove_file(path("out.gro")).unwrap();
    let written = run("out.xml", &[table]);
    assert!(written.status.success(), "{}", stderr(&written));
    assert!(fs::read_to_string(path("out.xml"))
        .unwrap()
        .contains("CustomCompoundBondForce"));

    // Names and bonds are all that a trajectory needs from the topology.
    let moved = mol()
        .arg("transform")
        .arg(path("chain.gro"))
        .arg("--structure")
        .arg(path("chain.top"))
        .arg("-o")
        .arg(path("whole.gro"))
        .arg("--whole")
        .output()
        .unwrap();
    assert!(moved.status.success(), "{}", stderr(&moved));
}
