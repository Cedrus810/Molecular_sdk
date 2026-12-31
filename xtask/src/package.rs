use std::fs::{self, File};
use std::io;
use std::path::Path;
use std::process::Command;

use flate2::{write::GzEncoder, Compression};
use serde::Deserialize;
use sha2::{Digest, Sha256};
use tar::Builder;

pub fn run(root: &Path, output: Option<&Path>) -> io::Result<()> {
    let status = Command::new("cargo")
        .args(["build", "--release", "-p", "mol-cli", "-p", "mol-capi"])
        .current_dir(root)
        .status()?;
    if !status.success() {
        return Err(io::Error::other(
            "failed to build the release CLI and C library",
        ));
    }
    let target = host_triple()?;
    let output = output
        .map(Path::to_path_buf)
        .unwrap_or_else(|| root.join("target/package"));
    fs::create_dir_all(&output)?;
    let package_name = format!("molecular-sdk-{}-{target}", env!("CARGO_PKG_VERSION"));
    let package_dir = output.join(&package_name);
    if package_dir.exists() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "{} already exists; choose a new --output directory",
                package_dir.display()
            ),
        ));
    }
    fs::create_dir(&package_dir)?;
    copy_file(
        &root.join("target/release/mol"),
        &package_dir.join("bin/mol"),
    )?;
    // The library file name depends on the platform.
    for name in [
        "libmolecular_sdk_c.so",
        "libmolecular_sdk_c.dylib",
        "molecular_sdk_c.dll",
    ] {
        let library = root.join("target/release").join(name);
        if library.is_file() {
            copy_file(&library, &package_dir.join("lib").join(name))?;
        }
    }
    copy_file(
        &root.join("bindings/c/molecular_sdk.h"),
        &package_dir.join("include/molecular_sdk.h"),
    )?;
    copy_file(
        &root.join("bindings/cpp/molecular_sdk.hpp"),
        &package_dir.join("include/molecular_sdk.hpp"),
    )?;
    for name in ["README.md", "CHANGELOG.md", "LICENSE", "molecular_sdk.md"] {
        copy_file(&root.join(name), &package_dir.join(name))?;
    }
    copy_file(
        &root.join("docs/formats/capabilities.md"),
        &package_dir.join("docs/formats/capabilities.md"),
    )?;
    copy_tree(
        &root.join("docs/decisions"),
        &package_dir.join("docs/decisions"),
    )?;
    copy_tree(
        &root.join("docs/reports/v0.1"),
        &package_dir.join("docs/reports/v0.1"),
    )?;
    copy_file(
        &root.join("docs/reports/current-progress.md"),
        &package_dir.join("docs/reports/current-progress.md"),
    )?;
    let manifest_text = fs::read_to_string(root.join("tests/fixtures/manifest.toml"))?;
    let manifest: FixtureManifest = toml::from_str(&manifest_text)
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
    copy_file(
        &root.join("tests/fixtures/manifest.toml"),
        &package_dir.join("fixtures/manifest.toml"),
    )?;
    for fixture in manifest.fixture {
        copy_file(
            &root.join("tests/fixtures").join(&fixture.name),
            &package_dir.join("fixtures").join(&fixture.name),
        )?;
    }
    copy_tree(&root.join("tests/interop"), &package_dir.join("interop"))?;
    fs::write(
        package_dir.join("PACKAGE.md"),
        format!(
            "# Molecular SDK {}\n\nTarget: `{target}`\n\nSmoke tests:\n\n```bash\n./bin/mol inspect fixtures/tiny.xyz --xyz-unit angstrom --json\n./bin/mol inspect fixtures/model.pdb --json\n./bin/mol validate fixtures/box.gro --json\n./bin/mol inspect fixtures/run.xtc --json\n./bin/mol inspect fixtures/external.h5 --json\n```\n",
            env!("CARGO_PKG_VERSION")
        ),
    )?;
    write_checksums(&package_dir)?;

    let archive = output.join(format!("{package_name}.tar.gz"));
    if archive.exists() {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!("{} already exists", archive.display()),
        ));
    }
    let file = File::create(&archive)?;
    let encoder = GzEncoder::new(file, Compression::default());
    let mut builder = Builder::new(encoder);
    builder.append_dir_all(&package_name, &package_dir)?;
    builder.into_inner()?.finish()?;
    let archive_hash = format!("{:x}", Sha256::digest(fs::read(&archive)?));
    println!("package: {}", package_dir.display());
    println!("archive: {}", archive.display());
    println!("sha256: {archive_hash}");
    Ok(())
}

fn host_triple() -> io::Result<String> {
    let output = Command::new("rustc").args(["-vV"]).output()?;
    if !output.status.success() {
        return Err(io::Error::other("rustc -vV failed"));
    }
    let text = String::from_utf8(output.stdout)
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
    text.lines()
        .find_map(|line| line.strip_prefix("host: ").map(str::to_owned))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "rustc host triple not found"))
}

fn copy_file(source: &Path, destination: &Path) -> io::Result<()> {
    if let Some(parent) = destination.parent() {
        fs::create_dir_all(parent)?;
    }
    fs::copy(source, destination).map(|_| ())
}

fn copy_tree(source: &Path, destination: &Path) -> io::Result<()> {
    fs::create_dir_all(destination)?;
    for entry in fs::read_dir(source)? {
        let entry = entry?;
        let file_type = entry.file_type()?;
        let target = destination.join(entry.file_name());
        if file_type.is_dir() {
            copy_tree(&entry.path(), &target)?;
        } else if file_type.is_file() {
            copy_file(&entry.path(), &target)?;
        }
    }
    Ok(())
}

fn write_checksums(root: &Path) -> io::Result<()> {
    let mut files = Vec::new();
    collect_files(root, root, &mut files)?;
    files.sort();
    let mut output = String::new();
    for relative in files {
        let bytes = fs::read(root.join(&relative))?;
        output.push_str(&format!("{:x}  {}\n", Sha256::digest(bytes), relative));
    }
    fs::write(root.join("SHA256SUMS"), output)
}

fn collect_files(root: &Path, directory: &Path, files: &mut Vec<String>) -> io::Result<()> {
    for entry in fs::read_dir(directory)? {
        let entry = entry?;
        let path = entry.path();
        if entry.file_type()?.is_dir() {
            collect_files(root, &path, files)?;
        } else {
            let relative = path
                .strip_prefix(root)
                .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
            files.push(relative.to_string_lossy().replace('\\', "/"));
        }
    }
    Ok(())
}

#[derive(Debug, Deserialize)]
struct FixtureManifest {
    fixture: Vec<Fixture>,
}

#[derive(Debug, Deserialize)]
struct Fixture {
    name: String,
}
