use std::fs;
use std::io::{BufReader, Read};
use std::path::Path;

use mol_core::{Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Time};

use super::{cell_from_lengths_angles, AmberReadOptions};
use crate::{NetcdfReader, ReadStatus, TrajectoryReader};

const FIELD_WIDTH: usize = 12;
const VELOCITY_TO_NM_PER_PS: f64 = 20.455 * 0.1;

#[derive(Debug, Clone, PartialEq)]
pub struct AmberCoordinates {
    pub frame: Frame,
    pub title: String,
}

pub(crate) fn read_path(
    path: &Path,
    expected_atoms: Option<usize>,
    options: AmberReadOptions,
) -> MolResult<AmberCoordinates> {
    let metadata = fs::metadata(path).map_err(|error| {
        MolError::invalid(format!(
            "cannot stat AMBER inpcrd {}: {error}",
            path.display()
        ))
    })?;
    if metadata.len() > options.max_input_bytes as u64 {
        return Err(MolError::invalid(format!(
            "AMBER inpcrd {} exceeds the size limit",
            path.display()
        )));
    }
    if is_netcdf(path)? {
        return read_netcdf(path, expected_atoms, &options);
    }
    let text = fs::read_to_string(path).map_err(|error| {
        MolError::invalid(format!(
            "cannot read AMBER inpcrd {}: {error}",
            path.display()
        ))
    })?;
    let lines = text
        .lines()
        .map(|line| line.trim_end_matches('\r'))
        .collect::<Vec<_>>();
    if lines.len() < 2 {
        return Err(error(
            path,
            1,
            "AMBER inpcrd requires title and count lines",
        ));
    }
    let title = lines[0].to_owned();
    let count_fields = lines[1]
        .split_whitespace()
        .map(str::to_owned)
        .collect::<Vec<_>>();
    if count_fields.is_empty() || count_fields.len() > 2 {
        return Err(error(
            path,
            2,
            "AMBER inpcrd count line requires atom count and optional time",
        ));
    }
    let atom_count = count_fields[0]
        .parse::<usize>()
        .map_err(|_| error(path, 2, "invalid AMBER inpcrd atom count"))?;
    if atom_count == 0 {
        return Err(error(path, 2, "AMBER inpcrd atom count must be positive"));
    }
    if atom_count > options.max_atoms {
        return Err(error(
            path,
            2,
            format!(
                "AMBER inpcrd atom count {atom_count} exceeds the configured cap {}",
                options.max_atoms
            ),
        ));
    }
    if expected_atoms.is_some_and(|expected| expected != atom_count) {
        return Err(error(
            path,
            2,
            format!(
                "AMBER inpcrd atom count {atom_count} does not match expected {expected_atoms:?}"
            ),
        ));
    }
    let time = count_fields
        .get(1)
        .map(|value| {
            let parsed = value
                .parse::<f64>()
                .map_err(|_| error(path, 2, "invalid AMBER inpcrd time"))?;
            Time::from_ps(parsed)
                .map_err(|error| MolError::at_path(path.display().to_string(), error.to_string()))
        })
        .transpose()?;

    let coordinate_lines = atom_count.div_ceil(2);
    let coordinate_start = 2;
    let coordinate_end = coordinate_start + coordinate_lines;
    if lines.len() < coordinate_end {
        return Err(error(
            path,
            lines.len() + 1,
            "AMBER inpcrd coordinate block is truncated",
        ));
    }
    let mut position_values = Vec::with_capacity(atom_count * 3);
    for (line_index, line) in lines
        .iter()
        .enumerate()
        .take(coordinate_end)
        .skip(coordinate_start)
    {
        position_values.extend(parse_fixed_floats(
            path,
            line,
            line_index + 1,
            "coordinate",
        )?);
    }
    if position_values.len() != atom_count * 3 {
        return Err(error(
            path,
            coordinate_end,
            format!(
                "AMBER inpcrd coordinate block has {} values; expected {}",
                position_values.len(),
                atom_count * 3
            ),
        ));
    }
    let positions = position_values
        .into_iter()
        .map(|value| value * 0.1)
        .collect::<Vec<_>>();

    let remaining = &lines[coordinate_end..];
    let (has_velocities, has_box) = match remaining.len() {
        0 => (false, false),
        1 => (false, true),
        n if n == coordinate_lines => (true, false),
        n if n == coordinate_lines + 1 => (true, true),
        n => {
            return Err(error(
                path,
                coordinate_end + 1,
                format!("unexpected AMBER inpcrd trailing line count {n}"),
            ))
        }
    };

    let mut velocities = None;
    let mut cursor = coordinate_end;
    if has_velocities {
        let mut values = Vec::with_capacity(atom_count * 3);
        for (line_index, line) in lines.iter().enumerate().skip(cursor).take(coordinate_lines) {
            values.extend(parse_fixed_floats(path, line, line_index + 1, "velocity")?);
        }
        if values.len() != atom_count * 3 {
            return Err(error(
                path,
                cursor + coordinate_lines,
                format!(
                    "AMBER inpcrd velocity block has {} values; expected {}",
                    values.len(),
                    atom_count * 3
                ),
            ));
        }
        velocities = Some(
            values
                .into_iter()
                .map(|value| value * VELOCITY_TO_NM_PER_PS)
                .collect::<Vec<_>>(),
        );
        cursor += coordinate_lines;
    }

    let mut cell = None;
    if has_box {
        let values = parse_fixed_floats(path, lines[cursor], cursor + 1, "box")?;
        if values.len() != 6 {
            return Err(error(
                path,
                cursor + 1,
                "AMBER inpcrd box line must contain six values",
            ));
        }
        let lengths = [values[0] * 0.1, values[1] * 0.1, values[2] * 0.1];
        let angles = [
            values[3].to_radians(),
            values[4].to_radians(),
            values[5].to_radians(),
        ];
        cell = Some(cell_from_lengths_angles(lengths, angles)?);
    }

    let mut frame = Frame::new(positions)?;
    frame.set_velocities(velocities)?;
    frame.set_cell(cell)?;
    frame.set_time(time)?;
    Ok(AmberCoordinates { frame, title })
}

fn open(path: &Path) -> MolResult<fs::File> {
    fs::File::open(path).map_err(|error| {
        MolError::invalid(format!(
            "cannot read AMBER inpcrd {}: {error}",
            path.display()
        ))
    })
}

/// AMBER writes NetCDF restart files by default, often under the same names as
/// text files.
fn is_netcdf(path: &Path) -> MolResult<bool> {
    let mut magic = Vec::new();
    open(path)?
        .take(3)
        .read_to_end(&mut magic)
        .map_err(|error| MolError::io(error.to_string()))?;
    Ok(magic == b"CDF")
}

fn read_netcdf(
    path: &Path,
    expected_atoms: Option<usize>,
    options: &AmberReadOptions,
) -> MolResult<AmberCoordinates> {
    let at_path = |message: String| MolError::at_path(path.display().to_string(), message);
    let mut reader = NetcdfReader::new(BufReader::new(open(path)?))?;
    if reader.frame_count() != 1 {
        return Err(at_path(format!(
            "expected one set of coordinates, found {} frames",
            reader.frame_count()
        )));
    }
    let mut frame = Frame::empty();
    if reader.read_into(&mut frame)? != ReadStatus::Ready {
        return Err(at_path("AMBER NetCDF restart file is truncated".to_owned()));
    }
    let atoms = frame.particle_count();
    if atoms == 0 || atoms > options.max_atoms || expected_atoms.is_some_and(|count| count != atoms)
    {
        return Err(at_path(format!(
            "AMBER NetCDF restart file has {atoms} atoms; expected {}",
            expected_atoms.map_or_else(|| format!("1 to {}", options.max_atoms), |n| n.to_string())
        )));
    }
    Ok(AmberCoordinates {
        frame,
        title: reader.title().to_owned(),
    })
}

fn parse_fixed_floats(
    path: &Path,
    line: &str,
    line_number: usize,
    field: &str,
) -> MolResult<Vec<f64>> {
    if !line.is_ascii() {
        return Err(error(
            path,
            line_number,
            format!("AMBER inpcrd {field} line must be ASCII"),
        ));
    }
    let mut values = Vec::new();
    let mut start = 0;
    while start < line.len() {
        let end = (start + FIELD_WIDTH).min(line.len());
        let text = line[start..end].trim();
        if !text.is_empty() {
            let value = text.parse::<f64>().map_err(|_| {
                error(
                    path,
                    line_number,
                    format!("invalid AMBER inpcrd {field} value {text}"),
                )
            })?;
            if !value.is_finite() {
                return Err(error(
                    path,
                    line_number,
                    format!("AMBER inpcrd {field} value must be finite"),
                ));
            }
            values.push(value);
        }
        start = end;
    }
    Ok(values)
}

fn error(path: &Path, line: usize, message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message)
            .with_path(path.display().to_string())
            .with_text_position(line, 1)
            .with_field("amber.inpcrd"),
    )
}
