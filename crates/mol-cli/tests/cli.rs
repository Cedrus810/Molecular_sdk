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
