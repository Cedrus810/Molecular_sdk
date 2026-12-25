//! Format detection from file extensions and bounded content prefixes.

use mol_core::{Diagnostic, DiagnosticCode, MolError, MolResult};

use crate::Capabilities;

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Format {
    Xyz,
    Pdb,
    Gro,
    Xtc,
    H5md,
}

impl Format {
    pub const fn extension(self) -> &'static str {
        match self {
            Self::Xyz => "xyz",
            Self::Pdb => "pdb",
            Self::Gro => "gro",
            Self::Xtc => "xtc",
            Self::H5md => "h5",
        }
    }

    pub fn capabilities(self) -> Capabilities {
        match self {
            Self::Xyz => Capabilities {
                sequential_read: true,
                sequential_write: true,
                random_access: false,
                partial_read: false,
                append: false,
                compression: false,
            },
            Self::Pdb | Self::Gro => Capabilities {
                sequential_read: true,
                sequential_write: true,
                random_access: false,
                partial_read: false,
                append: false,
                compression: false,
            },
            Self::Xtc => Capabilities {
                sequential_read: true,
                sequential_write: true,
                random_access: false,
                partial_read: false,
                append: false,
                compression: true,
            },
            Self::H5md => Capabilities {
                sequential_read: true,
                sequential_write: true,
                random_access: false,
                partial_read: false,
                append: false,
                compression: true,
            },
        }
    }
}

pub fn detect_format(extension: Option<&str>, prefix: &[u8]) -> MolResult<Format> {
    let prefix = &prefix[..prefix.len().min(4096)];
    let extension_format = extension
        .map(|value| value.trim_start_matches('.').to_ascii_lowercase())
        .and_then(|value| match value.as_str() {
            "xyz" => Some(Format::Xyz),
            "pdb" | "ent" => Some(Format::Pdb),
            "gro" => Some(Format::Gro),
            "xtc" => Some(Format::Xtc),
            "h5" | "h5md" => Some(Format::H5md),
            _ => None,
        });
    let mut content_format = detect_content(prefix);
    if extension_format == Some(Format::Gro)
        && content_format == Some(Format::Xyz)
        && numeric_prefix_is_ambiguous(prefix)
    {
        content_format = None;
    }

    match (extension_format, content_format) {
        (Some(extension), Some(content)) if extension != content => Err(MolError::diagnostic(
            Diagnostic::error(
                DiagnosticCode::FormatConflict,
                "file extension and content indicate different formats",
            )
            .with_expected(extension.extension())
            .with_actual(content.extension()),
        )),
        (Some(format), _) => Ok(format),
        (None, Some(format)) => Ok(format),
        (None, None) => Err(MolError::unsupported(
            "cannot determine molecular format from extension or content",
        )),
    }
}

fn detect_content(prefix: &[u8]) -> Option<Format> {
    if prefix.starts_with(b"\x89HDF\r\n\x1a\n") {
        return Some(Format::H5md);
    }
    if prefix.starts_with(&[0x00, 0x00, 0x07, 0xCB]) {
        return Some(Format::Xtc);
    }
    let text = String::from_utf8_lossy(prefix);
    let first_line = text.lines().next().unwrap_or("").trim();
    if first_line.parse::<usize>().is_ok() {
        if text.lines().nth(2).is_some_and(looks_like_gro_record) {
            return Some(Format::Gro);
        }
        return Some(Format::Xyz);
    }
    let upper = first_line.to_ascii_uppercase();
    if [
        "ATOM  ", "HETATM", "HEADER", "TITLE ", "MODEL ", "CRYST1", "CONECT", "REMARK", "END",
    ]
    .iter()
    .any(|candidate| upper.starts_with(candidate))
    {
        return Some(Format::Pdb);
    }
    None
}

fn numeric_prefix_is_ambiguous(prefix: &[u8]) -> bool {
    let text = String::from_utf8_lossy(prefix);
    text.lines().take(3).count() < 3
}

fn looks_like_gro_record(line: &str) -> bool {
    if line.len() < 44 {
        return false;
    }
    (20..44).step_by(8).all(|start| {
        line.get(start..start + 8)
            .is_some_and(|value| value.trim().parse::<f64>().is_ok())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detects_xyz_and_hdf5_content() {
        assert_eq!(
            detect_format(Some("xyz"), b"2\ncomment\n").unwrap(),
            Format::Xyz
        );
        assert_eq!(
            detect_format(None, b"\x89HDF\r\n\x1a\nrest").unwrap(),
            Format::H5md
        );
    }

    #[test]
    fn reports_extension_content_conflicts() {
        let error = detect_format(Some("pdb"), b"2\ncomment\n").unwrap_err();
        assert!(matches!(error, MolError::Diagnostic { .. }));
    }

    #[test]
    fn distinguishes_gro_from_xyz_numeric_headers() {
        let record = |name: &str, number: i32, x: f64| {
            format!(
                "{number:5}{residue:5}{name:5}{number:5}{x:8.3}{zero:8.3}{zero:8.3}",
                residue = "MOL",
                zero = 0.0
            )
        };
        let gro = format!(
            "2\nGRO title\n{}\n{}\n",
            record("C", 1, 0.1),
            record("O", 2, 0.2)
        );
        assert_eq!(
            detect_format(Some("gro"), gro.as_bytes()).unwrap(),
            Format::Gro
        );
        assert_eq!(detect_format(None, gro.as_bytes()).unwrap(), Format::Gro);
        assert_eq!(
            detect_format(Some("gro"), b"2\nshort prefix\n").unwrap(),
            Format::Gro
        );
        assert!(detect_format(Some("gro"), b"2\nxyz title\nC 0 0 0\nO 1 0 0\n").is_err());
    }
}
