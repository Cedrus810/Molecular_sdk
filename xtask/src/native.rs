//! Builds the C library and runs independent C and C++ programs against it.

use std::collections::BTreeSet;
use std::ffi::OsString;
use std::fs;
use std::io;
use std::path::{Path, PathBuf};
use std::process::Command;

const PROGRAMS: [(&str, &str, &str, &str); 2] = [
    ("CC", "cc", "-std=c11", "native_c.c"),
    ("CXX", "c++", "-std=c++17", "native_cpp.cpp"),
];

pub fn run(root: &Path) -> io::Result<()> {
    if !cfg!(unix) {
        println!("native validation skipped: only Unix linkers are supported");
        return Ok(());
    }
    let library = build(root)?;
    let directory = library
        .parent()
        .ok_or_else(|| io::Error::other("library has no parent directory"))?;
    check_symbols(root, &library)?;
    // Sanitizers replace malloc for the whole process, so they also detect
    // leaks and double frees of memory allocated by the library.
    let sanitize = ["-fsanitize=address,undefined", "-g"];
    let work = tempfile::tempdir()?;
    for (variable, default, standard, source) in PROGRAMS {
        let compiler = std::env::var_os(variable).unwrap_or_else(|| OsString::from(default));
        let program = work.path().join(source.replace('.', "_"));
        let compile = |extra: &[&str]| {
            Command::new(&compiler)
                .arg(standard)
                .args(["-Wall", "-Wextra", "-Werror"])
                .args(extra)
                .arg("-I")
                .arg(root.join("bindings/c"))
                .arg("-I")
                .arg(root.join("bindings/cpp"))
                .arg(root.join("tests/interop").join(source))
                .arg("-o")
                .arg(&program)
                .arg("-L")
                .arg(directory)
                .args(["-lmolecular_sdk_c", "-lm"])
                .arg(format!("-Wl,-rpath,{}", directory.display()))
                .output()
        };
        let sanitized = compile(&sanitize)?.status.success();
        if !sanitized {
            let output = compile(&[])?;
            if !output.status.success() {
                return Err(io::Error::other(format!(
                    "cannot compile {source}:\n{}",
                    String::from_utf8_lossy(&output.stderr)
                )));
            }
        }
        let output = work.path().join(format!("{source}.out"));
        fs::create_dir(&output)?;
        let status = Command::new(&program)
            .arg(root.join("tests/fixtures"))
            .arg(&output)
            .status()?;
        if !status.success() {
            return Err(io::Error::other(format!("{source} failed: {status}")));
        }
        println!(
            "{source}: passed {}",
            if sanitized {
                "with address and undefined-behavior sanitizers"
            } else {
                "without sanitizers, which this compiler lacks"
            }
        );
    }
    Ok(())
}

/// Builds the shared library and returns its path as reported by Cargo.
fn build(root: &Path) -> io::Result<PathBuf> {
    let output = Command::new("cargo")
        .args(["build", "-p", "mol-capi", "--message-format=json"])
        .current_dir(root)
        .stderr(std::process::Stdio::inherit())
        .output()?;
    if !output.status.success() {
        return Err(io::Error::other("failed to build mol-capi"));
    }
    String::from_utf8_lossy(&output.stdout)
        .lines()
        .filter_map(|line| serde_json::from_str::<serde_json::Value>(line).ok())
        .filter(|message| message["target"]["name"] == "molecular_sdk_c")
        .filter_map(|message| message["filenames"].as_array().cloned())
        .flatten()
        .filter_map(|name| name.as_str().map(PathBuf::from))
        .find(|path| {
            path.extension()
                .is_some_and(|extension| extension == "so" || extension == "dylib")
        })
        .ok_or_else(|| io::Error::other("Cargo reported no shared library for mol-capi"))
}

/// The library must export exactly the functions that the header declares.
fn check_symbols(root: &Path, library: &Path) -> io::Result<()> {
    let header = fs::read_to_string(root.join("bindings/c/molecular_sdk.h"))?;
    let declared = declared_functions(&header);
    let output = match Command::new("nm")
        .args(["-g", "--defined-only"])
        .args(cfg!(target_os = "linux").then_some("-D"))
        .arg(library)
        .output()
    {
        Ok(output) if output.status.success() => output,
        _ => {
            println!("symbol check skipped: nm is unavailable");
            return Ok(());
        }
    };
    let exported = String::from_utf8_lossy(&output.stdout)
        .lines()
        .filter_map(|line| line.split_whitespace().last())
        .map(|name| {
            if cfg!(target_os = "macos") {
                name.strip_prefix('_').unwrap_or(name)
            } else {
                name
            }
        })
        .filter(|name| name.starts_with("mol_"))
        .map(str::to_owned)
        .collect::<BTreeSet<_>>();
    if declared != exported {
        return Err(io::Error::other(format!(
            "header and library disagree; only in header: {:?}; only in library: {:?}",
            declared.difference(&exported).collect::<Vec<_>>(),
            exported.difference(&declared).collect::<Vec<_>>()
        )));
    }
    println!("{} exported functions match the header", exported.len());
    Ok(())
}

/// Names of the form `mol_name(` outside comments.
fn declared_functions(header: &str) -> BTreeSet<String> {
    let mut code = String::new();
    let mut rest = header;
    while let Some((before, after)) = rest.split_once("/*") {
        code.push_str(before);
        rest = after.split_once("*/").map_or("", |(_, after)| after);
    }
    code.push_str(rest);
    code.split('(')
        .filter_map(|part| {
            part.rsplit(|character: char| !character.is_ascii_alphanumeric() && character != '_')
                .next()
        })
        .filter(|name| name.starts_with("mol_"))
        .map(str::to_owned)
        .collect()
}
