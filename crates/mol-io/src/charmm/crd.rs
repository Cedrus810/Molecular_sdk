//! CHARMM coordinate-card reader (ordinary and EXT layouts).

use std::path::Path;

use mol_core::{Frame, MolError, MolResult};

use super::read_text;

pub struct CharmmCrdReader;

impl CharmmCrdReader {
    pub fn read_path(
        path: impl AsRef<Path>,
        expected_atoms: Option<usize>,
        max_input_bytes: usize,
    ) -> MolResult<Frame> {
        let path = path.as_ref();
        let text = read_text(path, max_input_bytes)?;
        Self::parse(&text, expected_atoms)
    }

    fn parse(text: &str, expected_atoms: Option<usize>) -> MolResult<Frame> {
        let mut lines = text.lines();
        let mut count_line = None;
        for line in &mut lines {
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('*') {
                continue;
            }
            count_line = Some(trimmed);
            break;
        }
        let count_line =
            count_line.ok_or_else(|| MolError::invalid("CHARMM CRD has no atom count"))?;
        let mut fields = count_line.split_whitespace();
        let count = fields
            .next()
            .and_then(|value| value.parse::<usize>().ok())
            .ok_or_else(|| MolError::invalid("invalid CHARMM CRD atom count"))?;
        let ext = fields
            .next()
            .is_some_and(|value| value.eq_ignore_ascii_case("EXT"));
        if expected_atoms.is_some_and(|expected| expected != count) {
            return Err(MolError::invalid("CHARMM CRD and PSF atom counts disagree"));
        }
        if count == 0 {
            return Err(MolError::invalid("CHARMM CRD contains no atoms"));
        }
        // The count is not yet known to be true, so nothing is reserved for it.
        let mut positions = Vec::new();
        for index in 0..count {
            let line = loop {
                match lines.next() {
                    Some(line)
                        if !line.trim().is_empty() && !line.trim_start().starts_with('*') =>
                    {
                        break line
                    }
                    Some(_) => continue,
                    None => {
                        return Err(MolError::invalid(
                            "CHARMM CRD coordinate section is truncated",
                        ))
                    }
                }
            };
            let (serial, xyz) = if ext {
                parse_ext_line(line, index + 1)?
            } else {
                parse_ordinary_line(line, index + 1)?
            };
            if serial != index + 1 {
                return Err(MolError::invalid(
                    "CHARMM CRD atom serials must be consecutive from one",
                ));
            }
            positions.extend_from_slice(&xyz);
        }
        Frame::new(positions)
    }
}

fn parse_ext_line(line: &str, expected: usize) -> MolResult<(usize, [f64; 3])> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    if fields.len() < 7 {
        return Err(MolError::invalid("invalid EXT CHARMM CRD coordinate line"));
    }
    let serial = fields[0]
        .parse::<usize>()
        .map_err(|_| MolError::invalid("invalid CHARMM CRD serial"))?;
    if serial != expected {
        return Err(MolError::invalid(
            "CHARMM CRD atom serials must be consecutive from one",
        ));
    }
    let x = parse_coordinate(fields[4])?;
    let y = parse_coordinate(fields[5])?;
    let z = parse_coordinate(fields[6])?;
    Ok((serial, [x, y, z]))
}

fn parse_ordinary_line(line: &str, expected: usize) -> MolResult<(usize, [f64; 3])> {
    let fields = line.split_whitespace().collect::<Vec<_>>();
    if fields.len() < 5 {
        return Err(MolError::invalid(
            "invalid ordinary CHARMM CRD coordinate line",
        ));
    }
    let serial = fields[0]
        .parse::<usize>()
        .map_err(|_| MolError::invalid("invalid CHARMM CRD serial"))?;
    if serial != expected {
        return Err(MolError::invalid(
            "CHARMM CRD atom serials must be consecutive from one",
        ));
    }
    let x = parse_coordinate(fields[2])?;
    let y = parse_coordinate(fields[3])?;
    let z = parse_coordinate(fields[4])?;
    Ok((serial, [x, y, z]))
}

fn parse_coordinate(text: &str) -> MolResult<f64> {
    let value = text
        .parse::<f64>()
        .map_err(|_| MolError::invalid(format!("invalid CHARMM CRD coordinate: {text}")))?;
    if !value.is_finite() {
        return Err(MolError::invalid("CHARMM CRD coordinate is not finite"));
    }
    Ok(value * 0.1)
}
