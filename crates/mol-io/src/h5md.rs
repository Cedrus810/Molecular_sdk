//! H5MD 1.x adapter for a single particle group and position trajectory.

use std::path::Path;

use hdf5::types::{FixedAscii, VarLenUnicode};
use hdf5::{Dataset, File, Group};
use mol_core::{Cell, Diagnostic, DiagnosticCode, Frame, MolError, MolResult, Periodicity, Time};
use ndarray::{Array1, Array3, Ix2, Ix3};

use crate::{Capabilities, Format, ReadStatus, TrajectoryReader, TrajectoryWriter, WriteSummary};

const POSITION_PATH: &str = "particles/all/position/value";
const STEP_PATH: &str = "particles/all/position/step";
const TIME_PATH: &str = "particles/all/position/time";
const BOX_PATH: &str = "particles/all/box/edges/value";

fn h5_error(error: impl std::fmt::Display, path: &str) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, error.to_string())
            .with_dataset_path(path)
            .with_field("h5md"),
    )
}

fn length_scale(unit: &str) -> MolResult<f64> {
    match unit {
        "nm" => Ok(1.0),
        "um" => Ok(1.0e3),
        "mm" => Ok(1.0e6),
        "m" => Ok(1.0e9),
        "angstrom" => Ok(0.1),
        _ => Err(MolError::unsupported(format!(
            "unsupported H5MD length unit: {unit}"
        ))),
    }
}

fn time_scale(unit: &str) -> MolResult<f64> {
    match unit {
        "ps" => Ok(1.0),
        "ns" => Ok(1.0e3),
        "us" => Ok(1.0e6),
        "ms" => Ok(1.0e9),
        "s" => Ok(1.0e12),
        _ => Err(MolError::unsupported(format!(
            "unsupported H5MD time unit: {unit}"
        ))),
    }
}

fn read_unit(object: &hdf5::Location, path: &str) -> MolResult<String> {
    let attribute = object.attr("unit").map_err(|error| h5_error(error, path))?;
    let value: VarLenUnicode = attribute
        .read_scalar()
        .map_err(|error| h5_error(error, path))?;
    Ok(value.as_str().to_owned())
}

fn write_unit(object: &hdf5::Location, unit: &str) -> MolResult<()> {
    let value = FixedAscii::<8>::from_ascii(unit.as_bytes())
        .map_err(|error| MolError::invalid(error.to_string()))?;
    let attribute = object
        .new_attr::<FixedAscii<8>>()
        .create("unit")
        .map_err(|error| h5_error(error, "unit"))?;
    attribute
        .write_scalar(&value)
        .map_err(|error| h5_error(error, "unit"))
}

fn read_boundary(group: &Group) -> MolResult<[Periodicity; 3]> {
    let attribute = group
        .attr("boundary")
        .map_err(|error| h5_error(error, "particles/all/box/boundary"))?;
    let values: Vec<VarLenUnicode> = attribute
        .read_raw()
        .map_err(|error| h5_error(error, "particles/all/box/boundary"))?;
    if values.len() != 3 {
        return Err(MolError::invalid(
            "H5MD box boundary must contain three values",
        ));
    }
    let mut boundary = [Periodicity::NonPeriodic; 3];
    for (axis, value) in values.iter().enumerate() {
        boundary[axis] = match value.as_str() {
            "periodic" => Periodicity::Periodic,
            "none" => Periodicity::NonPeriodic,
            other => {
                return Err(MolError::unsupported(format!(
                    "unsupported H5MD box boundary: {other}"
                )))
            }
        };
    }
    Ok(boundary)
}

fn write_boundary(group: &Group, boundary: [Periodicity; 3]) -> MolResult<()> {
    let mut fixed = Vec::with_capacity(3);
    for value in boundary {
        let text = match value {
            Periodicity::Periodic => "periodic",
            Periodicity::NonPeriodic => "none",
            Periodicity::Unknown => {
                return Err(MolError::unsupported(
                    "H5MD cannot represent unknown periodicity",
                ))
            }
        };
        fixed.push(
            FixedAscii::<8>::from_ascii(text.as_bytes())
                .map_err(|error| MolError::invalid(error.to_string()))?,
        );
    }
    let fixed: [FixedAscii<8>; 3] = fixed
        .try_into()
        .map_err(|_| MolError::invalid("H5MD boundary conversion failed"))?;
    let attribute = group
        .new_attr::<FixedAscii<8>>()
        .shape([3])
        .create("boundary")
        .map_err(|error| h5_error(error, "particles/all/box/boundary"))?;
    attribute
        .write_raw(&fixed)
        .map_err(|error| h5_error(error, "particles/all/box/boundary"))?;
    Ok(())
}

enum BoxReader {
    None,
    Fixed(Cell),
    Variable {
        value: Dataset,
        step: Dataset,
        time: Option<Dataset>,
        boundary: [Periodicity; 3],
        cuboid: bool,
        length_scale: f64,
        time_scale: f64,
    },
}

struct ReaderInner {
    position: Dataset,
    step: Dataset,
    time: Option<Dataset>,
    box_reader: BoxReader,
    length_scale: f64,
    time_scale: f64,
    frames: usize,
    frame_index: usize,
}

pub struct H5mdReader {
    _file: File,
    inner: Option<ReaderInner>,
}

impl H5mdReader {
    pub fn new(path: impl AsRef<Path>) -> MolResult<Self> {
        let file = File::open(path).map_err(|error| h5_error(error, "/"))?;
        let h5md = file
            .group("h5md")
            .map_err(|error| h5_error(error, "h5md"))?;
        let version: Vec<i32> = h5md
            .attr("version")
            .and_then(|attribute| attribute.read_raw())
            .map_err(|error| h5_error(error, "h5md/version"))?;
        if version.as_slice() != [1, 0] {
            return Err(MolError::unsupported(format!(
                "unsupported H5MD version: {version:?}"
            )));
        }
        let particles = match file.group("particles") {
            Ok(group) => group,
            Err(_) => {
                return Ok(Self {
                    _file: file,
                    inner: None,
                });
            }
        };
        let names = particles
            .member_names()
            .map_err(|error| h5_error(error, "particles"))?;
        let mut groups = Vec::new();
        for name in names {
            if let Ok(group) = particles.group(&name) {
                groups.push(group);
            }
        }
        if groups.len() != 1 {
            return Err(MolError::invalid(format!(
                "H5MD particle group count is {}, expected exactly one",
                groups.len()
            )));
        }
        let group = &groups[0];
        let position_group = group
            .group("position")
            .map_err(|error| h5_error(error, "particles/all/position"))?;
        let position = position_group
            .dataset("value")
            .map_err(|error| h5_error(error, POSITION_PATH))?;
        let step = position_group
            .dataset("step")
            .map_err(|error| h5_error(error, STEP_PATH))?;
        let time = position_group.dataset("time").ok();
        let shape = position.shape();
        if shape.len() != 3 || shape[2] != 3 || shape[0] == 0 || shape[1] == 0 {
            return Err(MolError::invalid(
                "H5MD position must have shape [frames, particles, 3] with nonzero dimensions",
            ));
        }
        let frames = shape[0];
        if step.shape() != [frames] {
            return Err(MolError::invalid(
                "H5MD step length does not match position frames",
            ));
        }
        if time
            .as_ref()
            .is_some_and(|dataset| dataset.shape() != [frames])
        {
            return Err(MolError::invalid(
                "H5MD time length does not match position frames",
            ));
        }
        let position_unit = read_unit(&position, POSITION_PATH)?;
        let position_scale = length_scale(&position_unit)?;
        let position_time_scale = match &time {
            Some(dataset) => time_scale(&read_unit(dataset, TIME_PATH)?)?,
            None => 1.0,
        };
        let box_reader = match group.group("box") {
            Ok(box_group) => {
                let dimension: i64 = box_group
                    .attr("dimension")
                    .and_then(|attribute| attribute.read_scalar())
                    .map_err(|error| h5_error(error, "particles/all/box/dimension"))?;
                if dimension != 3 {
                    return Err(MolError::invalid("H5MD box dimension must be 3"));
                }
                let boundary = read_boundary(&box_group)?;
                match box_group.dataset("edges") {
                    Ok(dataset) => {
                        let unit = read_unit(&dataset, "particles/all/box/edges")?;
                        let cell = read_fixed_box(&dataset, boundary, &unit)
                            .map_err(|error| h5_error(error, "particles/all/box/edges"))?;
                        BoxReader::Fixed(cell)
                    }
                    Err(_) => match box_group.group("edges") {
                        Ok(edges) => {
                            let value = edges
                                .dataset("value")
                                .map_err(|error| h5_error(error, BOX_PATH))?;
                            let box_step = edges
                                .dataset("step")
                                .map_err(|error| h5_error(error, "particles/all/box/edges/step"))?;
                            let box_time = edges.dataset("time").ok();
                            if box_time.is_some() != time.is_some() {
                                return Err(MolError::invalid(
                                    "H5MD box time presence does not match position time",
                                ));
                            }
                            let box_shape = value.shape();
                            let cuboid =
                                match box_shape.as_slice() {
                                    [frame_count, 3] if *frame_count == frames => true,
                                    [frame_count, 3, 3] if *frame_count == frames => false,
                                    _ => return Err(MolError::invalid(
                                        "H5MD variable box shape does not match position frames",
                                    )),
                                };
                            if box_step.shape() != [frames]
                                || box_time
                                    .as_ref()
                                    .is_some_and(|dataset| dataset.shape() != [frames])
                            {
                                return Err(MolError::invalid(
                                    "H5MD box step/time length does not match position frames",
                                ));
                            }
                            let box_length_scale = length_scale(&read_unit(&value, BOX_PATH)?)?;
                            let box_time_scale = match &box_time {
                                Some(dataset) => time_scale(&read_unit(
                                    dataset,
                                    "particles/all/box/edges/time",
                                )?)?,
                                None => 1.0,
                            };
                            BoxReader::Variable {
                                value,
                                step: box_step,
                                time: box_time,
                                boundary,
                                cuboid,
                                length_scale: box_length_scale,
                                time_scale: box_time_scale,
                            }
                        }
                        Err(_)
                            if boundary
                                .iter()
                                .all(|value| *value == Periodicity::NonPeriodic) =>
                        {
                            BoxReader::None
                        }
                        Err(error) => return Err(h5_error(error, "particles/all/box/edges")),
                    },
                }
            }
            Err(_) => BoxReader::None,
        };
        Ok(Self {
            _file: file,
            inner: Some(ReaderInner {
                position,
                step,
                time,
                box_reader,
                length_scale: position_scale,
                time_scale: position_time_scale,
                frames,
                frame_index: 0,
            }),
        })
    }
}

fn read_fixed_box(dataset: &Dataset, boundary: [Periodicity; 3], unit: &str) -> MolResult<Cell> {
    let scale = length_scale(unit)?;
    let shape = dataset.shape();
    let vectors = match shape.as_slice() {
        [3] => {
            let values: Vec<f64> = dataset
                .read_raw()
                .map_err(|error| h5_error(error, "particles/all/box/edges"))?;
            [
                [values[0] * scale, 0.0, 0.0],
                [0.0, values[1] * scale, 0.0],
                [0.0, 0.0, values[2] * scale],
            ]
        }
        [3, 3] => {
            let values: Vec<f64> = dataset
                .read_raw()
                .map_err(|error| h5_error(error, "particles/all/box/edges"))?;
            [
                [values[0] * scale, values[1] * scale, values[2] * scale],
                [values[3] * scale, values[4] * scale, values[5] * scale],
                [values[6] * scale, values[7] * scale, values[8] * scale],
            ]
        }
        _ => {
            return Err(MolError::invalid(
                "H5MD fixed box must have shape [3] or [3, 3]",
            ))
        }
    };
    Cell::new(vectors, boundary).map_err(|error| MolError::invalid(error.to_string()))
}

impl TrajectoryReader for H5mdReader {
    fn capabilities(&self) -> Capabilities {
        Format::H5md.capabilities()
    }

    fn read_into(&mut self, frame: &mut Frame) -> MolResult<ReadStatus> {
        let Some(inner) = self.inner.as_mut() else {
            return Ok(ReadStatus::End);
        };
        if inner.frame_index >= inner.frames {
            return Ok(ReadStatus::End);
        }
        let index = inner.frame_index;
        let result = (|| -> MolResult<()> {
            let step = inner
                .step
                .read_slice_1d::<i64, _>(index..index + 1)
                .map_err(|error| h5_error(error, STEP_PATH))?[0];
            let time = match &inner.time {
                Some(dataset) => {
                    let value = dataset
                        .read_slice_1d::<f64, _>(index..index + 1)
                        .map_err(|error| h5_error(error, TIME_PATH))?[0]
                        * inner.time_scale;
                    Some(
                        Time::from_ps(value)
                            .map_err(|error| MolError::invalid(error.to_string()))?,
                    )
                }
                None => None,
            };
            let positions = inner
                .position
                .read_slice::<f64, _, Ix3>((index..index + 1, .., ..))
                .map_err(|error| h5_error(error, POSITION_PATH))?;
            let positions = positions
                .as_slice()
                .ok_or_else(|| MolError::invalid("H5MD position slice is not contiguous"))?
                .iter()
                .map(|value| value * inner.length_scale)
                .collect::<Vec<_>>();
            let cell = match &inner.box_reader {
                BoxReader::None => None,
                BoxReader::Fixed(cell) => Some(*cell),
                BoxReader::Variable {
                    value,
                    step: box_step,
                    time: box_time,
                    boundary,
                    cuboid,
                    length_scale,
                    time_scale: box_time_scale,
                } => {
                    let expected_step = inner
                        .step
                        .read_slice_1d::<i64, _>(index..index + 1)
                        .map_err(|error| h5_error(error, STEP_PATH))?[0];
                    let actual_step = box_step
                        .read_slice_1d::<i64, _>(index..index + 1)
                        .map_err(|error| h5_error(error, "particles/all/box/edges/step"))?[0];
                    if expected_step != actual_step {
                        return Err(MolError::invalid(
                            "H5MD box step does not match position step",
                        ));
                    }
                    if let (Some(position_time), Some(box_time)) = (&inner.time, box_time) {
                        let expected = position_time
                            .read_slice_1d::<f64, _>(index..index + 1)
                            .map_err(|error| h5_error(error, TIME_PATH))?[0]
                            * inner.time_scale;
                        let actual = box_time
                            .read_slice_1d::<f64, _>(index..index + 1)
                            .map_err(|error| h5_error(error, "particles/all/box/edges/time"))?[0]
                            * box_time_scale;
                        if expected != actual {
                            return Err(MolError::invalid(
                                "H5MD box time does not match position time",
                            ));
                        }
                    }
                    let vectors = if *cuboid {
                        let values = value
                            .read_slice::<f64, _, Ix2>((index..index + 1, ..))
                            .map_err(|error| h5_error(error, BOX_PATH))?;
                        let values = values
                            .as_slice()
                            .ok_or_else(|| MolError::invalid("H5MD box slice is not contiguous"))?;
                        [
                            [values[0] * length_scale, 0.0, 0.0],
                            [0.0, values[1] * length_scale, 0.0],
                            [0.0, 0.0, values[2] * length_scale],
                        ]
                    } else {
                        let values = value
                            .read_slice::<f64, _, Ix3>((index..index + 1, .., ..))
                            .map_err(|error| h5_error(error, BOX_PATH))?;
                        let values = values
                            .as_slice()
                            .ok_or_else(|| MolError::invalid("H5MD box slice is not contiguous"))?;
                        [
                            [
                                values[0] * length_scale,
                                values[1] * length_scale,
                                values[2] * length_scale,
                            ],
                            [
                                values[3] * length_scale,
                                values[4] * length_scale,
                                values[5] * length_scale,
                            ],
                            [
                                values[6] * length_scale,
                                values[7] * length_scale,
                                values[8] * length_scale,
                            ],
                        ]
                    };
                    Some(
                        Cell::new(vectors, *boundary)
                            .map_err(|error| MolError::invalid(error.to_string()))?,
                    )
                }
            };
            frame.clear_optional_fields();
            frame
                .set_positions(positions)
                .map_err(|error| MolError::invalid(error.to_string()))?;
            frame.set_step(Some(step));
            frame.set_time(time)?;
            frame.set_cell(cell)?;
            inner.frame_index += 1;
            Ok(())
        })();
        if result.is_err() {
            *frame = Frame::empty();
        }
        result.map(|_| ReadStatus::Ready)
    }
}

struct WriterDatasets {
    step: Dataset,
    time: Option<Dataset>,
    position: Dataset,
    box_value: Option<Dataset>,
}

pub struct H5mdWriter {
    file: Option<File>,
    datasets: Option<WriterDatasets>,
    frames: usize,
    particles: usize,
    boundary: [Periodicity; 3],
    has_time: bool,
    has_cell: bool,
    failed: bool,
}

impl H5mdWriter {
    pub fn new(path: impl AsRef<Path>) -> MolResult<Self> {
        let file = File::create_excl(path).map_err(|error| h5_error(error, "/"))?;
        let h5md = file
            .create_group("h5md")
            .map_err(|error| h5_error(error, "h5md"))?;
        let version = h5md
            .new_attr::<i32>()
            .shape([2])
            .create("version")
            .map_err(|error| h5_error(error, "h5md/version"))?;
        version
            .write_raw(&[1, 0])
            .map_err(|error| h5_error(error, "h5md/version"))?;
        let creator = h5md
            .create_group("creator")
            .map_err(|error| h5_error(error, "h5md/creator"))?;
        let name = FixedAscii::<64>::from_ascii(b"Molecular SDK")
            .map_err(|error| MolError::invalid(error.to_string()))?;
        let creator_name = creator
            .new_attr::<FixedAscii<64>>()
            .create("name")
            .map_err(|error| h5_error(error, "h5md/creator/name"))?;
        creator_name
            .write_scalar(&name)
            .map_err(|error| h5_error(error, "h5md/creator/name"))?;
        let software_version = FixedAscii::<32>::from_ascii(env!("CARGO_PKG_VERSION").as_bytes())
            .map_err(|error| MolError::invalid(error.to_string()))?;
        let creator_version = creator
            .new_attr::<FixedAscii<32>>()
            .create("version")
            .map_err(|error| h5_error(error, "h5md/creator/version"))?;
        creator_version
            .write_scalar(&software_version)
            .map_err(|error| h5_error(error, "h5md/creator/version"))?;
        file.flush().map_err(|error| h5_error(error, "/"))?;
        Ok(Self {
            file: Some(file),
            datasets: None,
            frames: 0,
            particles: 0,
            boundary: [Periodicity::NonPeriodic; 3],
            has_time: false,
            has_cell: false,
            failed: false,
        })
    }

    fn initialize(&mut self, frame: &Frame) -> MolResult<()> {
        if frame.step().is_none() {
            return Err(MolError::unsupported(
                "H5MD writing requires an explicit step",
            ));
        }
        if frame.velocities().is_some() || frame.forces().is_some() {
            return Err(MolError::unsupported(
                "H5MD position writer cannot preserve velocities or forces",
            ));
        }
        let particles = frame.particle_count();
        if particles == 0 || particles > i32::MAX as usize {
            return Err(MolError::invalid("H5MD particle count is out of range"));
        }
        let boundary = frame
            .cell()
            .map_or([Periodicity::NonPeriodic; 3], |cell| cell.periodicity);
        if boundary.contains(&Periodicity::Unknown) {
            return Err(MolError::unsupported(
                "H5MD cannot represent unknown periodicity",
            ));
        }
        let file = self
            .file
            .as_ref()
            .ok_or_else(|| MolError::io("H5MD writer is in a failed state"))?;
        let particles_group = file
            .create_group("particles")
            .map_err(|error| h5_error(error, "particles"))?;
        let group = particles_group
            .create_group("all")
            .map_err(|error| h5_error(error, "particles/all"))?;
        let position_group = group
            .create_group("position")
            .map_err(|error| h5_error(error, "particles/all/position"))?;
        let step_dataset = position_group
            .new_dataset::<i64>()
            .shape(0..)
            .chunk(2)
            .create("step")
            .map_err(|error| h5_error(error, STEP_PATH))?;
        let time_dataset = if frame.time().is_some() {
            let dataset = position_group
                .new_dataset::<f64>()
                .shape(0..)
                .chunk(2)
                .create("time")
                .map_err(|error| h5_error(error, TIME_PATH))?;
            write_unit(&dataset, "ps")?;
            Some(dataset)
        } else {
            None
        };
        let position_dataset = position_group
            .new_dataset::<f64>()
            .shape((0.., particles, 3))
            .chunk((2, particles, 3))
            .shuffle()
            .deflate(6)
            .create("value")
            .map_err(|error| h5_error(error, POSITION_PATH))?;
        write_unit(&position_dataset, "nm")?;

        let box_group = group
            .create_group("box")
            .map_err(|error| h5_error(error, "particles/all/box"))?;
        let dimension = box_group
            .new_attr::<i64>()
            .create("dimension")
            .map_err(|error| h5_error(error, "particles/all/box/dimension"))?;
        dimension
            .write_scalar(&3)
            .map_err(|error| h5_error(error, "particles/all/box/dimension"))?;
        write_boundary(&box_group, boundary)?;
        let box_value = if frame.cell().is_some() {
            let edges = box_group
                .create_group("edges")
                .map_err(|error| h5_error(error, "particles/all/box/edges"))?;
            edges
                .link_hard("/particles/all/position/step", "step")
                .map_err(|error| h5_error(error, "particles/all/box/edges/step"))?;
            if frame.time().is_some() {
                edges
                    .link_hard("/particles/all/position/time", "time")
                    .map_err(|error| h5_error(error, "particles/all/box/edges/time"))?;
            }
            let dataset = edges
                .new_dataset::<f64>()
                .shape((0.., 3, 3))
                .chunk((2, 3, 3))
                .create("value")
                .map_err(|error| h5_error(error, BOX_PATH))?;
            write_unit(&dataset, "nm")?;
            Some(dataset)
        } else {
            None
        };
        self.datasets = Some(WriterDatasets {
            step: step_dataset,
            time: time_dataset,
            position: position_dataset,
            box_value,
        });
        self.particles = particles;
        self.boundary = boundary;
        self.has_time = frame.time().is_some();
        self.has_cell = frame.cell().is_some();
        Ok(())
    }
}

impl TrajectoryWriter for H5mdWriter {
    fn capabilities(&self) -> Capabilities {
        Format::H5md.capabilities()
    }

    fn write_frame(&mut self, frame: &Frame) -> MolResult<()> {
        if self.failed {
            return Err(MolError::io("H5MD writer is in a failed state"));
        }
        frame.validate()?;
        if self.datasets.is_none() {
            if let Err(error) = self.initialize(frame) {
                self.failed = true;
                return Err(error);
            }
        } else {
            if frame.particle_count() != self.particles {
                return Err(MolError::invalid(
                    "H5MD particle count changed between frames",
                ));
            }
            if frame.time().is_some() != self.has_time {
                return Err(MolError::invalid(
                    "H5MD time presence changed between frames",
                ));
            }
            if frame.cell().is_some() != self.has_cell {
                return Err(MolError::invalid(
                    "H5MD cell presence changed between frames",
                ));
            }
            if frame
                .cell()
                .is_some_and(|cell| cell.periodicity != self.boundary)
            {
                return Err(MolError::invalid(
                    "H5MD box boundary changed between frames",
                ));
            }
        }
        let result = (|| -> MolResult<()> {
            let datasets = self
                .datasets
                .as_ref()
                .ok_or_else(|| MolError::io("H5MD writer is not initialized"))?;
            let file = self
                .file
                .as_ref()
                .ok_or_else(|| MolError::io("H5MD writer is in a failed state"))?;
            let next = self.frames + 1;
            let step = frame
                .step()
                .ok_or_else(|| MolError::unsupported("H5MD writing requires an explicit step"))?;
            datasets
                .step
                .resize(next)
                .map_err(|error| h5_error(error, STEP_PATH))?;
            datasets
                .step
                .write_slice(&Array1::from_vec(vec![step]), (self.frames..next,))
                .map_err(|error| h5_error(error, STEP_PATH))?;
            if let (Some(dataset), Some(time)) = (&datasets.time, frame.time()) {
                dataset
                    .resize(next)
                    .map_err(|error| h5_error(error, TIME_PATH))?;
                dataset
                    .write_slice(&Array1::from_vec(vec![time.as_ps()]), (self.frames..next,))
                    .map_err(|error| h5_error(error, TIME_PATH))?;
            }
            datasets
                .position
                .resize((next, self.particles, 3))
                .map_err(|error| h5_error(error, POSITION_PATH))?;
            let positions =
                Array3::from_shape_vec((1, self.particles, 3), frame.positions().to_vec())
                    .map_err(|error| MolError::invalid(error.to_string()))?;
            datasets
                .position
                .write_slice(&positions, (self.frames..next, .., ..))
                .map_err(|error| h5_error(error, POSITION_PATH))?;
            if let (Some(dataset), Some(cell)) = (&datasets.box_value, frame.cell()) {
                dataset
                    .resize((next, 3, 3))
                    .map_err(|error| h5_error(error, BOX_PATH))?;
                let values = cell.vectors.into_iter().flatten().collect::<Vec<_>>();
                let box_values = Array3::from_shape_vec((1, 3, 3), values)
                    .map_err(|error| MolError::invalid(error.to_string()))?;
                dataset
                    .write_slice(&box_values, (self.frames..next, .., ..))
                    .map_err(|error| h5_error(error, BOX_PATH))?;
            }
            file.flush().map_err(|error| h5_error(error, "/"))?;
            self.frames = next;
            Ok(())
        })();
        if let Err(error) = result {
            self.failed = true;
            return Err(error);
        }
        Ok(())
    }

    fn finish(mut self) -> MolResult<WriteSummary> {
        if self.failed {
            return Err(MolError::io("H5MD writer is in a failed state"));
        }
        if let Some(file) = self.file.take() {
            file.close().map_err(|error| h5_error(error, "/"))?;
        }
        Ok(WriteSummary {
            format: Format::H5md,
            frames: self.frames as u64,
            particles: self.particles,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_frame(frame_index: usize, particles: usize, with_time: bool, with_cell: bool) -> Frame {
        let mut positions = Vec::with_capacity(particles * 3);
        for atom in 0..particles {
            positions.extend_from_slice(&[
                atom as f64 * 0.137 + frame_index as f64 * 0.01,
                -0.4 + atom as f64 * 0.071,
                0.9 - atom as f64 * 0.053,
            ]);
        }
        let mut frame = Frame::new(positions).unwrap();
        frame.set_step(Some((frame_index * 50) as i64));
        if with_time {
            frame
                .set_time(Some(Time::from_ps(frame_index as f64 * 0.1).unwrap()))
                .unwrap();
        }
        if with_cell {
            frame
                .set_cell(Some(
                    Cell::new(
                        [
                            [4.0 + frame_index as f64 * 0.01, 0.1, 0.2],
                            [0.3, 4.5, 0.4],
                            [0.5, 0.6, 5.0],
                        ],
                        [Periodicity::Periodic; 3],
                    )
                    .unwrap(),
                ))
                .unwrap();
        }
        frame
    }

    fn assert_frames_equal(actual: &Frame, expected: &Frame) {
        assert_eq!(actual.particle_count(), expected.particle_count());
        assert_eq!(actual.step(), expected.step());
        assert_eq!(actual.time(), expected.time());
        assert_eq!(actual.cell(), expected.cell());
        for (actual, expected) in actual.positions().iter().zip(expected.positions()) {
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn round_trips_variable_box_step_time_and_positions() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("roundtrip.h5");
        let expected = (0..4)
            .map(|index| make_frame(index, 12, true, true))
            .collect::<Vec<_>>();
        {
            let mut writer = H5mdWriter::new(&path).unwrap();
            for frame in &expected {
                writer.write_frame(frame).unwrap();
            }
            let summary = writer.finish().unwrap();
            assert_eq!(summary.frames, 4);
            assert_eq!(summary.particles, 12);
        }
        let mut reader = H5mdReader::new(&path).unwrap();
        let mut actual = Frame::empty();
        for expected in &expected {
            assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::Ready);
            assert_frames_equal(&actual, expected);
        }
        assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::End);
    }

    #[test]
    fn round_trips_without_time_or_cell() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("minimal.h5");
        let expected = make_frame(0, 2, false, false);
        let mut writer = H5mdWriter::new(&path).unwrap();
        writer.write_frame(&expected).unwrap();
        writer.finish().unwrap();
        let mut reader = H5mdReader::new(&path).unwrap();
        let mut actual = Frame::empty();
        assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::Ready);
        assert_frames_equal(&actual, &expected);
        assert_eq!(reader.read_into(&mut actual).unwrap(), ReadStatus::End);
    }

    #[test]
    fn reads_fixed_box_and_converts_units() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("fixed.h5");
        let file = File::create(&path).unwrap();
        let h5md = file.create_group("h5md").unwrap();
        let version = h5md.new_attr::<i32>().shape([2]).create("version").unwrap();
        version.write_raw(&[1, 0]).unwrap();
        let particles = file.create_group("particles").unwrap();
        let group = particles.create_group("all").unwrap();
        let position = group.create_group("position").unwrap();
        position
            .new_dataset::<i64>()
            .shape(2)
            .create("step")
            .unwrap()
            .write_raw(&[0_i64, 50])
            .unwrap();
        let time = position
            .new_dataset::<f64>()
            .shape(2)
            .create("time")
            .unwrap();
        time.write_raw(&[0.0_f64, 0.2]).unwrap();
        write_unit(&time, "ns").unwrap();
        let value = position
            .new_dataset::<f64>()
            .shape((2, 1, 3))
            .create("value")
            .unwrap();
        value
            .write_raw(&[1.0_f64, 2.0, 3.0, 4.0, 5.0, 6.0])
            .unwrap();
        write_unit(&value, "angstrom").unwrap();
        let box_group = group.create_group("box").unwrap();
        box_group
            .new_attr::<i64>()
            .create("dimension")
            .unwrap()
            .write_scalar(&3)
            .unwrap();
        write_boundary(&box_group, [Periodicity::Periodic; 3]).unwrap();
        let edges = box_group
            .new_dataset::<f64>()
            .shape((3, 3))
            .create("edges")
            .unwrap();
        edges
            .write_raw(&[0.01_f64, 0.0, 0.0, 0.0, 0.02, 0.0, 0.0, 0.0, 0.03])
            .unwrap();
        write_unit(&edges, "um").unwrap();
        file.close().unwrap();

        let mut reader = H5mdReader::new(&path).unwrap();
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.step(), Some(0));
        assert_eq!(frame.time().unwrap().as_ps(), 0.0);
        assert_eq!(frame.positions(), &[0.1, 0.2, 0.30000000000000004]);
        assert_eq!(frame.cell().unwrap().vectors[0], [10.0, 0.0, 0.0]);
        assert_eq!(frame.cell().unwrap().vectors[1], [0.0, 20.0, 0.0]);
        assert_eq!(frame.cell().unwrap().vectors[2], [0.0, 0.0, 30.0]);
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
        assert_eq!(frame.step(), Some(50));
        assert_eq!(frame.time().unwrap().as_ps(), 200.0);
        for (actual, expected) in frame.positions().iter().zip([0.4_f64, 0.5, 0.6]) {
            assert!((actual - expected).abs() < 1.0e-12);
        }
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn rejects_unknown_units_multiple_groups_and_truncated_files() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("unknown-unit.h5");
        let file = File::create(&path).unwrap();
        let h5md = file.create_group("h5md").unwrap();
        h5md.new_attr::<i32>()
            .shape([2])
            .create("version")
            .unwrap()
            .write_raw(&[1, 0])
            .unwrap();
        let particles = file.create_group("particles").unwrap();
        let group = particles.create_group("all").unwrap();
        let position = group.create_group("position").unwrap();
        position
            .new_dataset::<i64>()
            .shape(1)
            .create("step")
            .unwrap()
            .write_raw(&[0_i64])
            .unwrap();
        let value = position
            .new_dataset::<f64>()
            .shape((1, 1, 3))
            .create("value")
            .unwrap();
        value.write_raw(&[0.0_f64; 3]).unwrap();
        write_unit(&value, "furlong").unwrap();
        file.close().unwrap();
        assert!(H5mdReader::new(&path).is_err());

        let valid = dir.path().join("valid.h5");
        let mut writer = H5mdWriter::new(&valid).unwrap();
        writer.write_frame(&make_frame(0, 2, true, true)).unwrap();
        writer.finish().unwrap();
        let bytes = std::fs::read(&valid).unwrap();
        let truncated = dir.path().join("truncated.h5");
        std::fs::write(&truncated, &bytes[..bytes.len() / 2]).unwrap();
        let mut frame = Frame::empty();
        let result =
            H5mdReader::new(&truncated).and_then(|mut reader| reader.read_into(&mut frame));
        assert!(result.is_err());
    }

    #[test]
    fn writer_rejects_missing_step_velocities_and_count_changes() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reject.h5");
        let mut writer = H5mdWriter::new(&path).unwrap();
        let mut frame = make_frame(0, 2, true, true);
        frame.set_step(None);
        assert!(writer.write_frame(&frame).is_err());
        drop(writer);

        let path = dir.path().join("velocity.h5");
        let mut writer = H5mdWriter::new(&path).unwrap();
        let mut frame = make_frame(0, 2, true, true);
        frame.set_velocities(Some(vec![0.0; 6])).unwrap();
        assert!(writer.write_frame(&frame).is_err());
        drop(writer);

        let path = dir.path().join("count.h5");
        let mut writer = H5mdWriter::new(&path).unwrap();
        writer.write_frame(&make_frame(0, 2, true, true)).unwrap();
        assert!(writer.write_frame(&make_frame(1, 3, true, true)).is_err());
    }

    #[test]
    fn reader_accepts_empty_h5md_without_particles() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("empty.h5");
        let writer = H5mdWriter::new(&path).unwrap();
        writer.finish().unwrap();
        let mut reader = H5mdReader::new(&path).unwrap();
        let mut frame = Frame::empty();
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
    }

    #[test]
    fn reads_external_reference_fixture_with_matching_semantic_hash() {
        let bytes = include_bytes!("../../../tests/fixtures/external.h5");
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("external.h5");
        std::fs::write(&path, bytes).unwrap();
        let mut reader = H5mdReader::new(&path).unwrap();
        let mut frame = Frame::empty();
        let mut hash = 0xcbf29ce484222325_u64;
        for index in 0..4 {
            assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::Ready);
            assert_eq!(frame.particle_count(), 2);
            assert_eq!(frame.step(), Some(index * 50));
            hash = hash_u64(hash, 2);
            hash = hash_u64(hash, frame.step().unwrap() as u64);
            hash = hash_double(hash, frame.time().unwrap().as_ps());
            for value in frame.cell().unwrap().vectors.iter().flatten() {
                hash = hash_double(hash, *value);
            }
            for value in frame.positions() {
                hash = hash_double(hash, *value);
            }
        }
        assert_eq!(reader.read_into(&mut frame).unwrap(), ReadStatus::End);
        assert_eq!(hash, 0x4cec8b81b0c51064);
    }

    fn hash_u64(mut hash: u64, value: u64) -> u64 {
        for shift in [56, 48, 40, 32, 24, 16, 8, 0] {
            hash ^= (value >> shift) & 0xff;
            hash = hash.wrapping_mul(0x100000001b3);
        }
        hash
    }

    fn hash_double(hash: u64, value: f64) -> u64 {
        hash_u64(hash, value.to_bits())
    }
}
