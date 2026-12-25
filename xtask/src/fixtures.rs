use std::fs;
use std::io;
use std::path::Path;

use serde::Deserialize;
use sha2::{Digest, Sha256};

#[derive(Debug, Deserialize)]
struct Manifest {
    fixture: Vec<Fixture>,
}

#[derive(Debug, Deserialize)]
struct Fixture {
    id: String,
    name: String,
    sha256: String,
}

pub fn verify(root: &Path) -> io::Result<()> {
    let manifest_path = root.join("tests/fixtures/manifest.toml");
    let text = fs::read_to_string(&manifest_path)?;
    let manifest: Manifest =
        toml::from_str(&text).map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
    if manifest.fixture.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "fixture manifest is empty",
        ));
    }
    for fixture in &manifest.fixture {
        let path = root.join("tests/fixtures").join(&fixture.name);
        let bytes = fs::read(&path).map_err(|error| {
            io::Error::new(
                error.kind(),
                format!(
                    "{} ({}) is unavailable: {error}",
                    fixture.id,
                    path.display()
                ),
            )
        })?;
        let actual = format!("{:x}", Sha256::digest(bytes));
        if actual != fixture.sha256 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{} ({}) checksum mismatch: expected {}, got {actual}",
                    fixture.id,
                    path.display(),
                    fixture.sha256
                ),
            ));
        }
        println!("{} {} ok", fixture.id, fixture.name);
    }
    Ok(())
}
