//! Reading of positions, velocities, forces, and boxes frame by frame.

use std::collections::HashMap;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::path::Path;

use hdf5::{Dataset, File, Group};
use mol_core::{Cell, Frame, MolError, MolResult, Periodicity, Time};
use ndarray::{Ix2, Ix3};

use super::structure::{self, StoredStructure};
use super::units::{force_scale, length_scale, read_unit, time_scale, velocity_scale};
use super::{h5_error, read_strings};
use crate::{Capabilities, Format, ReadStatus, StructureMetadata, TrajectoryReader};

enum Steps {
    Listed(Dataset),
    Regular { increment: i64, offset: i64 },
}

enum Times {
    Listed { values: Dataset, scale: f64 },
    Regular { increment: f64, offset: f64 },
}

/// The steps and times at which one H5MD element was stored.
struct TimeAxis {
    steps: Steps,
    times: Option<Times>,
    frames: usize,
    path: String,
}

impl TimeAxis {
    fn open(group: &Group, frames: usize, path: &str) -> MolResult<Self> {
        let step_path = format!("{path}/step");
        let step = group
            .dataset("step")
            .map_err(|error| h5_error(error, &step_path))?;
        let steps = if step.is_scalar() {
            Steps::Regular {
                increment: step
                    .read_scalar()
                    .map_err(|error| h5_error(error, &step_path))?,
                offset: match step.attr("offset") {
                    Ok(offset) => offset
                        .read_scalar()
                        .map_err(|error| h5_error(error, &step_path))?,
                    Err(_) => 0,
                },
            }
        } else {
            check_length(&step, frames, &step_path)?;
            Steps::Listed(step)
        };
        let time_path = format!("{path}/time");
        let times = match group.dataset("time") {
            Err(_) => None,
            Ok(time) => {
                let scale = time_scale(&read_unit(&time, &time_path)?)?;
                Some(if time.is_scalar() {
                    let increment: f64 = time
                        .read_scalar()
                        .map_err(|error| h5_error(error, &time_path))?;
                    let offset: f64 = match time.attr("offset") {
                        Ok(offset) => offset
                            .read_scalar()
                            .map_err(|error| h5_error(error, &time_path))?,
                        Err(_) => 0.0,
                    };
                    Times::Regular {
                        increment: increment * scale,
                        offset: offset * scale,
                    }
                } else {
                    check_length(&time, frames, &time_path)?;
                    Times::Listed {
                        values: time,
                        scale,
                    }
                })
            }
        };
        Ok(Self {
            steps,
            times,
            frames,
            path: path.to_owned(),
        })
    }

    fn step(&self, index: usize) -> MolResult<i64> {
        match &self.steps {
            Steps::Listed(values) => Ok(values
                .read_slice_1d::<i64, _>(index..index + 1)
                .map_err(|error| h5_error(error, &format!("{}/step", self.path)))?[0]),
            Steps::Regular { increment, offset } => i64::try_from(index)
                .ok()
                .and_then(|index| index.checked_mul(*increment))
                .and_then(|step| step.checked_add(*offset))
                .ok_or_else(|| {
                    h5_error("the step is out of range", &format!("{}/step", self.path))
                }),
        }
    }

    fn time(&self, index: usize) -> MolResult<Option<f64>> {
        Ok(match &self.times {
            None => None,
            Some(Times::Listed { values, scale }) => Some(
                values
                    .read_slice_1d::<f64, _>(index..index + 1)
                    .map_err(|error| h5_error(error, &format!("{}/time", self.path)))?[0]
                    * scale,
            ),
            Some(Times::Regular { increment, offset }) => Some(index as f64 * increment + offset),
        })
    }

    /// Finds the row stored at `step`. Steps increase, so a search suffices when
    /// the row is not at the expected index.
    fn locate(&self, step: i64, expected: usize) -> MolResult<Option<usize>> {
        if expected < self.frames && self.step(expected)? == step {
            return Ok(Some(expected));
        }
        let (mut low, mut high) = (0, self.frames);
        while low < high {
            let middle = low + (high - low) / 2;
            let found = self.step(middle)?;
            match found.cmp(&step) {
                std::cmp::Ordering::Equal => return Ok(Some(middle)),
                std::cmp::Ordering::Less => low = middle + 1,
                std::cmp::Ordering::Greater => high = middle,
            }
        }
        Ok(None)
    }
}

fn check_length(dataset: &Dataset, frames: usize, path: &str) -> MolResult<()> {
    if dataset.shape() == [frames] {
        Ok(())
    } else {
        Err(h5_error(
            format!(
                "length {:?} does not match {frames} stored frames",
                dataset.shape()
            ),
            path,
        ))
    }
}

/// A `[frames, particles, 3]` element.
struct VectorSeries {
    values: Dataset,
    axis: TimeAxis,
    scale: f64,
    path: String,
    /// Row after the last one read.
    next: usize,
    matched: usize,
}

impl VectorSeries {
    fn open(group: &Group, path: &str, unit_scale: fn(&str) -> MolResult<f64>) -> MolResult<Self> {
        let value_path = format!("{path}/value");
        let values = group
            .dataset("value")
            .map_err(|error| h5_error(error, &value_path))?;
        let shape = values.shape();
        if shape.len() != 3 || shape[1] == 0 || shape[2] != 3 {
            return Err(h5_error(
                format!("expected shape [frames, particles, 3], found {shape:?}"),
                &value_path,
            ));
        }
        let axis = TimeAxis::open(group, shape[0], path)?;
        let scale = unit_scale(&read_unit(&values, &value_path)?)?;
        Ok(Self {
            values,
            axis,
            scale,
            path: value_path,
            next: 0,
            matched: 0,
        })
    }

    fn particles(&self) -> usize {
        self.values.shape()[1]
    }

    fn read(&self, index: usize, order: Option<&[usize]>) -> MolResult<Vec<f64>> {
        let values = self
            .values
            .read_slice::<f64, _, Ix3>((index..index + 1, .., ..))
            .map_err(|error| h5_error(error, &self.path))?;
        let values = values
            .as_slice()
            .ok_or_else(|| h5_error("the stored slice is not contiguous", &self.path))?;
        Ok(match order {
            None => values.iter().map(|value| value * self.scale).collect(),
            Some(order) => order
                .iter()
                .flat_map(|row| &values[row * 3..row * 3 + 3])
                .map(|value| value * self.scale)
                .collect(),
        })
    }

    /// Values stored at `step`, if any.
    fn read_at(&mut self, step: i64, order: Option<&[usize]>) -> MolResult<Option<Vec<f64>>> {
        let Some(index) = self.axis.locate(step, self.next)? else {
            return Ok(None);
        };
        let values = self.read(index, order)?;
        self.next = index + 1;
        self.matched += 1;
        Ok(Some(values))
    }
}

/// Particle identifiers that change from frame to frame, as LAMMPS writes them.
struct ChangingIds {
    values: Dataset,
    axis: TimeAxis,
    path: String,
    /// Position of each identifier in the first frame, which fixes the order.
    slots: HashMap<i64, usize>,
    first: Vec<i64>,
    next: usize,
}

impl ChangingIds {
    fn open(group: &Group, particles: usize, path: &str) -> MolResult<Self> {
        let value_path = format!("{path}/value");
        let values = group
            .dataset("value")
            .map_err(|error| h5_error(error, &value_path))?;
        let shape = values.shape();
        if shape.len() != 2 || shape[0] == 0 || shape[1] != particles {
            return Err(h5_error(
                format!("expected shape [frames, {particles}], found {shape:?}"),
                &value_path,
            ));
        }
        let mut ids = Self {
            axis: TimeAxis::open(group, shape[0], path)?,
            values,
            path: value_path,
            slots: HashMap::new(),
            first: Vec::new(),
            next: 0,
        };
        ids.first = ids.row(0)?;
        ids.slots = ids
            .first
            .iter()
            .enumerate()
            .map(|(slot, id)| (*id, slot))
            .collect();
        if ids.slots.len() != particles {
            return Err(h5_error("particle identifiers repeat", &ids.path));
        }
        Ok(ids)
    }

    fn row(&self, index: usize) -> MolResult<Vec<i64>> {
        let values = self
            .values
            .read_slice::<i64, _, Ix2>((index..index + 1, ..))
            .map_err(|error| h5_error(error, &self.path))?;
        Ok(values.iter().copied().collect())
    }

    /// Stored row of every particle in first-frame order, or `None` if unchanged.
    fn order(&mut self, step: i64) -> MolResult<Option<Vec<usize>>> {
        let index = self.axis.locate(step, self.next)?.ok_or_else(|| {
            h5_error(
                format!("no particle identifiers at step {step}"),
                &self.path,
            )
        })?;
        self.next = index + 1;
        let ids = self.row(index)?;
        if ids == self.first {
            return Ok(None);
        }
        let mut order = vec![usize::MAX; ids.len()];
        for (row, id) in ids.iter().enumerate() {
            match self.slots.get(id) {
                Some(slot) if order[*slot] == usize::MAX => order[*slot] = row,
                _ => {
                    return Err(h5_error(
                        format!("the set of particles changed at step {step}"),
                        &self.path,
                    ))
                }
            }
        }
        Ok(Some(order))
    }
}

enum BoxReader {
    None,
    Fixed(Cell),
    Variable {
        values: Dataset,
        axis: TimeAxis,
        boundary: [Periodicity; 3],
        cuboid: bool,
        scale: f64,
        path: String,
    },
}

fn box_vectors(values: &[f64], scale: f64) -> Option<[[f64; 3]; 3]> {
    match *values {
        [x, y, z] => Some([
            [x * scale, 0.0, 0.0],
            [0.0, y * scale, 0.0],
            [0.0, 0.0, z * scale],
        ]),
        [ax, ay, az, bx, by, bz, cx, cy, cz] => Some([
            [ax * scale, ay * scale, az * scale],
            [bx * scale, by * scale, bz * scale],
            [cx * scale, cy * scale, cz * scale],
        ]),
        _ => None,
    }
}

fn read_boundary(group: &Group, path: &str) -> MolResult<[Periodicity; 3]> {
    let path = format!("{path}/boundary");
    let attribute = group
        .attr("boundary")
        .map_err(|error| h5_error(error, &path))?;
    let values = read_strings(&attribute, &path)?;
    let [x, y, z] = values.as_slice() else {
        return Err(MolError::invalid(
            "H5MD box boundary must contain three values",
        ));
    };
    let periodicity = |value: &str| match value {
        "periodic" => Ok(Periodicity::Periodic),
        "none" => Ok(Periodicity::NonPeriodic),
        other => Err(MolError::unsupported(format!(
            "unsupported H5MD box boundary: {other}"
        ))),
    };
    Ok([periodicity(x)?, periodicity(y)?, periodicity(z)?])
}

impl BoxReader {
    fn open(particles: &Group, position: &TimeAxis, path: &str) -> MolResult<Self> {
        let Ok(group) = particles.group("box") else {
            return Ok(Self::None);
        };
        let path = format!("{path}/box");
        let dimension: i64 = group
            .attr("dimension")
            .and_then(|attribute| attribute.read_scalar())
            .map_err(|error| h5_error(error, &format!("{path}/dimension")))?;
        if dimension != 3 {
            return Err(MolError::invalid("H5MD box dimension must be 3"));
        }
        let boundary = read_boundary(&group, &path)?;
        let path = format!("{path}/edges");
        if let Ok(edges) = group.dataset("edges") {
            let scale = length_scale(&read_unit(&edges, &path)?)?;
            if !matches!(edges.shape().as_slice(), [3] | [3, 3]) {
                return Err(MolError::invalid(
                    "H5MD fixed box must have shape [3] or [3, 3]",
                ));
            }
            let values: Vec<f64> = edges.read_raw().map_err(|error| h5_error(error, &path))?;
            let vectors = box_vectors(&values, scale)
                .ok_or_else(|| h5_error("the box is incomplete", &path))?;
            return Cell::new(vectors, boundary)
                .map(Self::Fixed)
                .map_err(|error| h5_error(error, &path));
        }
        let edges = match group.group("edges") {
            Ok(edges) => edges,
            Err(_) if boundary == [Periodicity::NonPeriodic; 3] => return Ok(Self::None),
            Err(error) => return Err(h5_error(error, &path)),
        };
        let value_path = format!("{path}/value");
        let values = edges
            .dataset("value")
            .map_err(|error| h5_error(error, &value_path))?;
        let shape = values.shape();
        let cuboid = match shape.as_slice() {
            [frames, 3] if *frames == position.frames => true,
            [frames, 3, 3] if *frames == position.frames => false,
            _ => {
                return Err(h5_error(
                    "the variable box shape does not match the position frames",
                    &value_path,
                ))
            }
        };
        let axis = TimeAxis::open(&edges, shape[0], &path)?;
        if axis.times.is_some() != position.times.is_some() {
            return Err(MolError::invalid(
                "H5MD box time presence does not match position time",
            ));
        }
        Ok(Self::Variable {
            scale: length_scale(&read_unit(&values, &value_path)?)?,
            values,
            axis,
            boundary,
            cuboid,
            path: value_path,
        })
    }

    fn read(&self, index: usize, step: i64, time: Option<f64>) -> MolResult<Option<Cell>> {
        let (values, axis, boundary, cuboid, scale, path) = match self {
            Self::None => return Ok(None),
            Self::Fixed(cell) => return Ok(Some(*cell)),
            Self::Variable {
                values,
                axis,
                boundary,
                cuboid,
                scale,
                path,
            } => (values, axis, boundary, cuboid, scale, path),
        };
        if axis.step(index)? != step {
            return Err(MolError::invalid(
                "H5MD box step does not match position step",
            ));
        }
        if axis.time(index)? != time {
            return Err(MolError::invalid(
                "H5MD box time does not match position time",
            ));
        }
        let row = if *cuboid {
            values
                .read_slice::<f64, _, Ix2>((index..index + 1, ..))
                .map(|values| values.iter().copied().collect::<Vec<_>>())
        } else {
            values
                .read_slice::<f64, _, Ix3>((index..index + 1, .., ..))
                .map(|values| values.iter().copied().collect::<Vec<_>>())
        }
        .map_err(|error| h5_error(error, path))?;
        let vectors =
            box_vectors(&row, *scale).ok_or_else(|| h5_error("the box is incomplete", path))?;
        Cell::new(vectors, *boundary)
            .map(Some)
            .map_err(|error| h5_error(error, path))
    }
}

struct ReaderInner {
    position: VectorSeries,
    velocity: Option<VectorSeries>,
    force: Option<VectorSeries>,
    ids: Option<ChangingIds>,
    box_reader: BoxReader,
    frame_index: usize,
    skipped: bool,
}

/// The HDF5 library panics on some damaged files, for example when a stored size is
/// zero. Callers get an error instead.
fn contain<T>(read: impl FnOnce() -> MolResult<T>) -> MolResult<T> {
    catch_unwind(AssertUnwindSafe(read)).unwrap_or_else(|_| {
        Err(MolError::invalid(
            "the HDF5 file is damaged and cannot be read",
        ))
    })
}

pub struct H5mdReader {
    _file: File,
    inner: Option<ReaderInner>,
    structure: Option<StructureMetadata>,
    warnings: Vec<String>,
}

impl H5mdReader {
    pub fn new(path: impl AsRef<Path>) -> MolResult<Self> {
        contain(|| Self::open(path.as_ref()))
    }

    fn open(path: &Path) -> MolResult<Self> {
        let file = File::open(path).map_err(|error| h5_error(error, "/"))?;
        let h5md = file
            .group("h5md")
            .map_err(|error| h5_error(error, "h5md"))?;
        let version: Vec<i32> = h5md
            .attr("version")
            .and_then(|attribute| attribute.read_raw())
            .map_err(|error| h5_error(error, "h5md/version"))?;
        // Minor versions only add to the format.
        if version.len() != 2 || version[0] != 1 {
            return Err(MolError::unsupported(format!(
                "unsupported H5MD version: {version:?}"
            )));
        }
        let Ok(particles) = file.group("particles") else {
            return Ok(Self {
                _file: file,
                inner: None,
                structure: None,
                warnings: Vec::new(),
            });
        };
        let names = particles
            .member_names()
            .map_err(|error| h5_error(error, "particles"))?;
        let mut groups = names
            .into_iter()
            .filter_map(|name| Some((particles.group(&name).ok()?, name)))
            .collect::<Vec<_>>();
        let (Some((group, name)), true) = (groups.pop(), groups.is_empty()) else {
            return Err(MolError::invalid(
                "an H5MD file must have exactly one particle group",
            ));
        };
        let base = format!("particles/{name}");
        let mut warnings = Vec::new();

        let path = format!("{base}/position");
        let position = group
            .group("position")
            .map_err(|error| h5_error(error, &path))
            .and_then(|element| VectorSeries::open(&element, &path, length_scale))?;
        if position.axis.frames == 0 {
            return Err(h5_error("there are no frames", &path));
        }
        let count = position.particles();
        let mut optional = |element: &str, unit_scale| -> MolResult<Option<VectorSeries>> {
            let path = format!("{base}/{element}");
            let Ok(member) = group.group(element) else {
                if group.link_exists(element) {
                    warnings.push(format!("{path} does not vary with time and was ignored"));
                }
                return Ok(None);
            };
            let series = VectorSeries::open(&member, &path, unit_scale)?;
            if series.particles() != count {
                return Err(h5_error(
                    format!(
                        "{} particle(s) do not match {count} position(s)",
                        series.particles()
                    ),
                    &path,
                ));
            }
            Ok(Some(series))
        };
        let velocity = optional("velocity", velocity_scale)?;
        let force = optional("force", force_scale)?;
        if group.link_exists("image") {
            warnings.push(format!(
                "{base}/image was ignored; positions are kept as stored"
            ));
        }
        let ids = match group.group("id") {
            Ok(element) => Some(ChangingIds::open(&element, count, &format!("{base}/id"))?),
            Err(_) => None,
        };
        let fixed_ids = match group.dataset("id") {
            Ok(dataset) => Some(
                dataset
                    .read_raw::<i64>()
                    .map_err(|error| h5_error(error, &format!("{base}/id")))?,
            ),
            Err(_) => None,
        };
        let box_reader = BoxReader::open(&group, &position.axis, &base)?;
        let StoredStructure {
            metadata,
            warnings: notes,
        } = structure::read(
            &file,
            count,
            ids.as_ref()
                .map(|ids| ids.first.as_slice())
                .or(fixed_ids.as_deref()),
        )?;
        warnings.extend(notes);
        Ok(Self {
            _file: file,
            inner: Some(ReaderInner {
                position,
                velocity,
                force,
                ids,
                box_reader,
                frame_index: 0,
                skipped: false,
            }),
            structure: metadata,
            warnings,
        })
    }
}

impl ReaderInner {
    fn read(&mut self, frame: &mut Frame) -> MolResult<()> {
        let index = self.frame_index;
        let step = self.position.axis.step(index)?;
        let time = self.position.axis.time(index)?;
        let order = match &mut self.ids {
            Some(ids) => ids.order(step)?,
            None => None,
        };
        let order = order.as_deref();
        let positions = self.position.read(index, order)?;
        let optional = |series: &mut Option<VectorSeries>| match series {
            Some(series) => series.read_at(step, order),
            None => Ok(None),
        };
        let velocities = optional(&mut self.velocity)?;
        let forces = optional(&mut self.force)?;
        let cell = self.box_reader.read(index, step, time)?;
        frame.clear_optional_fields();
        frame.set_positions(positions)?;
        frame.set_velocities(velocities)?;
        frame.set_forces(forces)?;
        frame.set_step(Some(step));
        frame.set_time(time.map(Time::from_ps).transpose()?)?;
        frame.set_cell(cell)?;
        self.frame_index += 1;
        Ok(())
    }

    fn at_end(&self) -> bool {
        self.frame_index >= self.position.axis.frames
    }
}

impl TrajectoryReader for H5mdReader {
    fn capabilities(&self) -> Capabilities {
        Format::H5md.capabilities()
    }

    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        let Some(inner) = self.inner.as_mut().filter(|inner| !inner.at_end()) else {
            return Ok(ReadStatus::End);
        };
        if let Err(error) = contain(|| inner.read(frame)) {
            *frame = Frame::empty();
            // Nothing after a damaged frame is read, so callers that go on see the end.
            inner.frame_index = inner.position.axis.frames;
            inner.skipped = true;
            return Err(error);
        }
        Ok(ReadStatus::Ready)
    }

    fn skip_frames(&mut self, count: u64) -> MolResult<u64> {
        let Some(inner) = self.inner.as_mut() else {
            return Ok(0);
        };
        let left = inner.position.axis.frames - inner.frame_index;
        let skipped = usize::try_from(count).unwrap_or(usize::MAX).min(left);
        inner.frame_index += skipped;
        inner.skipped |= skipped > 0;
        Ok(skipped as u64)
    }

    fn structure_metadata(&self) -> Option<&StructureMetadata> {
        self.structure.as_ref()
    }

    fn warnings(&self) -> Vec<String> {
        let mut warnings = self.warnings.clone();
        // Only a complete pass shows which values belong to no position frame.
        if let Some(inner) = self
            .inner
            .as_ref()
            .filter(|inner| inner.at_end() && !inner.skipped)
        {
            for (series, name) in [(&inner.velocity, "velocity"), (&inner.force, "force")] {
                let Some(series) = series else { continue };
                let unread = series.axis.frames.saturating_sub(series.matched);
                if unread > 0 {
                    warnings.push(format!(
                        "{unread} {name} frame(s) at steps without positions were not read"
                    ));
                }
            }
        }
        warnings
    }
}
