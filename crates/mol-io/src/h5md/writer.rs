//! Chunked writing of one particle group, one frame at a time.

use std::path::Path;

use hdf5::types::FixedAscii;
use hdf5::{Dataset, File, Group};
use mol_core::{Frame, MolError, MolResult, Periodicity};
use ndarray::{Array1, Array3};

use super::units::{self, write_unit};
use super::{h5_error, structure};
use crate::{
    Capabilities, Format, ParticleMetadata, StructureMetadata, TrajectoryWriter, WriteSummary,
};

/// GROMACS reads only this group name.
const GROUP: &str = "particles/system";

/// Width of the stored floating-point values.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum H5mdPrecision {
    /// Required by programs such as GROMACS that read only 32-bit coordinates.
    Single,
    #[default]
    Double,
}

fn write_text_attribute<const N: usize>(
    group: &Group,
    name: &str,
    text: &str,
    path: &str,
) -> MolResult<()> {
    let value = FixedAscii::<N>::from_ascii(text.as_bytes())
        .map_err(|error| MolError::invalid(error.to_string()))?;
    group
        .new_attr::<FixedAscii<N>>()
        .create(name)
        .and_then(|attribute| attribute.write_scalar(&value))
        .map_err(|error| h5_error(error, path))
}

fn write_version(group: &Group, version: [i32; 2], path: &str) -> MolResult<()> {
    group
        .new_attr::<i32>()
        .shape([2])
        .create("version")
        .and_then(|attribute| attribute.write_raw(&version))
        .map_err(|error| h5_error(error, path))
}

fn write_boundary(group: &Group, boundary: [Periodicity; 3]) -> MolResult<()> {
    let path = format!("{GROUP}/box/boundary");
    let mut values = [FixedAscii::<16>::new(); 3];
    for (value, periodicity) in values.iter_mut().zip(boundary) {
        let text = match periodicity {
            Periodicity::Periodic => "periodic",
            Periodicity::NonPeriodic => "none",
            Periodicity::Unknown => return Err(unknown_periodicity()),
        };
        *value = FixedAscii::from_ascii(text.as_bytes())
            .map_err(|error| MolError::invalid(error.to_string()))?;
    }
    group
        .new_attr::<FixedAscii<16>>()
        .shape([3])
        .create("boundary")
        .and_then(|attribute| attribute.write_raw(&values))
        .map_err(|error| h5_error(error, &path))
}

fn unknown_periodicity() -> MolError {
    MolError::unsupported("H5MD cannot represent unknown periodicity")
}

/// A growing `[frames, rows, 3]` dataset.
struct VectorValues {
    dataset: Dataset,
    rows: usize,
    precision: H5mdPrecision,
    path: String,
}

impl VectorValues {
    fn create(
        group: &Group,
        path: &str,
        rows: usize,
        unit: &str,
        precision: H5mdPrecision,
    ) -> MolResult<Self> {
        let path = format!("{path}/value");
        macro_rules! create {
            ($type:ty) => {
                group
                    .new_dataset::<$type>()
                    .shape((0.., rows, 3))
                    .chunk((2, rows, 3))
                    .shuffle()
                    .deflate(6)
                    .create("value")
            };
        }
        let dataset = match precision {
            H5mdPrecision::Single => create!(f32),
            H5mdPrecision::Double => create!(f64),
        }
        .map_err(|error| h5_error(error, &path))?;
        write_unit(&dataset, unit)?;
        Ok(Self {
            dataset,
            rows,
            precision,
            path,
        })
    }

    fn append(&self, index: usize, values: Vec<f64>) -> MolResult<()> {
        let shape = (1, self.rows, 3);
        let range = (index..index + 1, .., ..);
        self.dataset
            .resize((index + 1, self.rows, 3))
            .map_err(|error| h5_error(error, &self.path))?;
        match self.precision {
            H5mdPrecision::Double => Array3::from_shape_vec(shape, values)
                .map(|values| self.dataset.write_slice(&values, range)),
            H5mdPrecision::Single => {
                let narrow = values.iter().map(|value| *value as f32).collect::<Vec<_>>();
                if narrow.iter().any(|value| !value.is_finite()) {
                    return Err(h5_error(
                        "a value does not fit single precision",
                        &self.path,
                    ));
                }
                Array3::from_shape_vec(shape, narrow)
                    .map(|values| self.dataset.write_slice(&values, range))
            }
        }
        .map_err(|error| MolError::invalid(error.to_string()))?
        .map_err(|error| h5_error(error, &self.path))
    }
}

/// An element with its own steps, so that it may be absent from some frames.
struct VectorSeries {
    values: VectorValues,
    step: Dataset,
    time: Option<Dataset>,
    frames: usize,
    path: String,
}

impl VectorSeries {
    fn create(
        parent: &Group,
        name: &str,
        rows: usize,
        unit: &str,
        has_time: bool,
        precision: H5mdPrecision,
    ) -> MolResult<Self> {
        let path = format!("{GROUP}/{name}");
        let create = || -> hdf5::Result<(Group, Dataset, Option<Dataset>)> {
            let group = parent.create_group(name)?;
            let step = group
                .new_dataset::<i64>()
                .shape(0..)
                .chunk(2)
                .create("step")?;
            let time = has_time
                .then(|| {
                    group
                        .new_dataset::<f64>()
                        .shape(0..)
                        .chunk(2)
                        .create("time")
                })
                .transpose()?;
            Ok((group, step, time))
        };
        let (group, step, time) = create().map_err(|error| h5_error(error, &path))?;
        if let Some(time) = &time {
            write_unit(time, units::TIME)?;
        }
        Ok(Self {
            values: VectorValues::create(&group, &path, rows, unit, precision)?,
            step,
            time,
            frames: 0,
            path,
        })
    }

    fn append(&mut self, step: i64, time: Option<f64>, values: &[f64]) -> MolResult<()> {
        let (index, next) = (self.frames, self.frames + 1);
        self.step
            .resize(next)
            .and_then(|()| {
                self.step
                    .write_slice(&Array1::from_vec(vec![step]), (index..next,))
            })
            .map_err(|error| h5_error(error, &format!("{}/step", self.path)))?;
        if let (Some(dataset), Some(time)) = (&self.time, time) {
            dataset
                .resize(next)
                .and_then(|()| dataset.write_slice(&Array1::from_vec(vec![time]), (index..next,)))
                .map_err(|error| h5_error(error, &format!("{}/time", self.path)))?;
        }
        self.values.append(index, values.to_vec())?;
        self.frames = next;
        Ok(())
    }
}

struct WriterState {
    group: Group,
    position: VectorSeries,
    velocity: Option<VectorSeries>,
    force: Option<VectorSeries>,
    cell: Option<VectorValues>,
    boundary: [Periodicity; 3],
    has_time: bool,
    metadata: Option<StructureMetadata>,
    last_step: i64,
    /// Whether some frame lacked velocities or forces that another one has.
    sparse: bool,
}

pub struct H5mdWriter {
    file: Option<File>,
    state: Option<WriterState>,
    precision: H5mdPrecision,
    failed: bool,
}

impl H5mdWriter {
    pub fn new(path: impl AsRef<Path>) -> MolResult<Self> {
        let file = File::create_excl(path).map_err(|error| h5_error(error, "/"))?;
        let create = |path: &str| {
            file.create_group(path)
                .map_err(|error| h5_error(error, path))
        };
        let h5md = create("h5md")?;
        write_version(&h5md, [1, 1], "h5md/version")?;
        let creator = create("h5md/creator")?;
        write_text_attribute::<64>(&creator, "name", "Molecular SDK", "h5md/creator/name")?;
        write_text_attribute::<32>(
            &creator,
            "version",
            env!("CARGO_PKG_VERSION"),
            "h5md/creator/version",
        )?;
        let author = create("h5md/author")?;
        write_text_attribute::<8>(&author, "name", "N/A", "h5md/author/name")?;
        create("h5md/modules")?;
        let units = create("h5md/modules/units")?;
        write_version(&units, [1, 0], "h5md/modules/units/version")?;
        write_text_attribute::<8>(&units, "system", "SI", "h5md/modules/units/system")?;
        file.flush().map_err(|error| h5_error(error, "/"))?;
        Ok(Self {
            file: Some(file),
            state: None,
            precision: H5mdPrecision::Double,
            failed: false,
        })
    }

    /// Steps and times keep their full width at either precision.
    #[must_use]
    pub fn with_precision(mut self, precision: H5mdPrecision) -> Self {
        self.precision = precision;
        self
    }

    fn file(&self) -> MolResult<&File> {
        self.file
            .as_ref()
            .ok_or_else(|| MolError::io("H5MD writer is in a failed state"))
    }

    fn initialize(
        &self,
        frame: &Frame,
        metadata: Option<&StructureMetadata>,
    ) -> MolResult<WriterState> {
        let step = required_step(frame)?;
        let particles = frame.particle_count();
        if particles == 0 || particles > i32::MAX as usize {
            return Err(MolError::invalid("H5MD particle count is out of range"));
        }
        let boundary = frame
            .cell()
            .map_or([Periodicity::NonPeriodic; 3], |cell| cell.periodicity);
        if boundary.contains(&Periodicity::Unknown) {
            return Err(unknown_periodicity());
        }
        let file = self.file()?;
        let group = file
            .create_group("particles")
            .and_then(|_| file.create_group(GROUP))
            .map_err(|error| h5_error(error, GROUP))?;
        let has_time = frame.time().is_some();
        let position = VectorSeries::create(
            &group,
            "position",
            particles,
            units::LENGTH,
            has_time,
            self.precision,
        )?;
        let box_path = format!("{GROUP}/box");
        let box_group = group
            .create_group("box")
            .map_err(|error| h5_error(error, &box_path))?;
        // GROMACS reads the dimension as a 32-bit integer.
        box_group
            .new_attr::<i32>()
            .create("dimension")
            .and_then(|dimension| dimension.write_scalar(&3))
            .map_err(|error| h5_error(error, &box_path))?;
        write_boundary(&box_group, boundary)?;
        let cell = if frame.cell().is_some() {
            let path = format!("{box_path}/edges");
            let link = || -> hdf5::Result<Group> {
                let edges = box_group.create_group("edges")?;
                edges.link_hard(&format!("/{GROUP}/position/step"), "step")?;
                if has_time {
                    edges.link_hard(&format!("/{GROUP}/position/time"), "time")?;
                }
                Ok(edges)
            };
            let edges = link().map_err(|error| h5_error(error, &path))?;
            Some(VectorValues::create(
                &edges,
                &path,
                3,
                units::LENGTH,
                self.precision,
            )?)
        } else {
            None
        };
        if let Some(metadata) = metadata {
            structure::write(file, &group, metadata)?;
        }
        Ok(WriterState {
            group,
            position,
            velocity: None,
            force: None,
            cell,
            boundary,
            has_time,
            metadata: metadata.cloned(),
            last_step: step,
            sparse: false,
        })
    }

    fn write(&mut self, frame: &Frame, metadata: Option<&StructureMetadata>) -> MolResult<()> {
        frame.validate()?;
        if metadata.is_some_and(|metadata| metadata.particles.len() != frame.particle_count()) {
            return Err(MolError::invalid(
                "H5MD particle metadata does not match the particle count",
            ));
        }
        let mut state = match self.state.take() {
            Some(state) => {
                state.check(frame, metadata)?;
                state
            }
            None => self.initialize(frame, metadata)?,
        };
        state.append(frame, self.precision)?;
        self.file()?.flush().map_err(|error| h5_error(error, "/"))?;
        self.state = Some(state);
        Ok(())
    }

    fn write_checked(
        &mut self,
        frame: &Frame,
        metadata: Option<&StructureMetadata>,
    ) -> MolResult<()> {
        if self.failed {
            return Err(MolError::io("H5MD writer is in a failed state"));
        }
        let result = self.write(frame, metadata);
        self.failed = result.is_err();
        result
    }
}

fn required_step(frame: &Frame) -> MolResult<i64> {
    frame
        .step()
        .ok_or_else(|| MolError::unsupported("H5MD writing requires an explicit step"))
}

fn same_identity(first: &ParticleMetadata, second: &ParticleMetadata) -> bool {
    // Atom numbers may restart in every model of a structure file.
    first.name == second.name
        && first.residue_name == second.residue_name
        && first.residue_number == second.residue_number
        && first.chain_id == second.chain_id
}

impl WriterState {
    fn check(&self, frame: &Frame, metadata: Option<&StructureMetadata>) -> MolResult<()> {
        if frame.particle_count() != self.position.values.rows {
            return Err(MolError::invalid(
                "H5MD particle count changed between frames",
            ));
        }
        if frame.time().is_some() != self.has_time {
            return Err(MolError::invalid(
                "H5MD time presence changed between frames",
            ));
        }
        if frame.cell().is_some() != self.cell.is_some() {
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
        if let (Some(known), Some(metadata)) = (&self.metadata, metadata) {
            if !known
                .particles
                .iter()
                .zip(&metadata.particles)
                .all(|(known, particle)| same_identity(known, particle))
            {
                return Err(MolError::invalid(
                    "H5MD particle identities changed between frames",
                ));
            }
        }
        Ok(())
    }

    fn append(&mut self, frame: &Frame, precision: H5mdPrecision) -> MolResult<()> {
        let step = required_step(frame)?;
        let time = frame.time().map(|time| time.as_ps());
        let index = self.position.frames;
        self.sparse |= index > 0
            && (frame.velocities().is_some() != self.velocity.is_some()
                || frame.forces().is_some() != self.force.is_some());
        // Only the step ties sparse velocities and forces to their frame.
        if self.sparse && step <= self.last_step {
            return Err(MolError::unsupported(
                "H5MD frames with and without velocities or forces need increasing steps",
            ));
        }
        self.last_step = step;
        self.position.append(step, time, frame.positions())?;
        for (series, values, name, unit) in [
            (
                &mut self.velocity,
                frame.velocities(),
                "velocity",
                units::VELOCITY,
            ),
            (&mut self.force, frame.forces(), "force", units::FORCE),
        ] {
            let Some(values) = values else { continue };
            if series.is_none() {
                *series = Some(VectorSeries::create(
                    &self.group,
                    name,
                    values.len() / 3,
                    unit,
                    self.has_time,
                    precision,
                )?);
            }
            if let Some(series) = series {
                series.append(step, time, values)?;
            }
        }
        if let (Some(values), Some(cell)) = (&self.cell, frame.cell()) {
            values.append(index, cell.vectors.into_iter().flatten().collect())?;
        }
        Ok(())
    }
}

impl TrajectoryWriter for H5mdWriter {
    fn capabilities(&self) -> Capabilities {
        Format::H5md.capabilities()
    }

    fn write_frame(&mut self, frame: &Frame) -> MolResult<()> {
        self.write_checked(frame, None)
    }

    fn write_frame_with_metadata(
        &mut self,
        frame: &Frame,
        names: Option<&[String]>,
        _comment: Option<&str>,
    ) -> MolResult<()> {
        let metadata = names.map(|names| StructureMetadata {
            particles: names
                .iter()
                .map(|name| ParticleMetadata::new(name.clone()))
                .collect(),
            bonds: Vec::new(),
        });
        self.write_checked(frame, metadata.as_ref())
    }

    fn write_frame_with_structure_metadata(
        &mut self,
        frame: &Frame,
        metadata: Option<&StructureMetadata>,
        _comment: Option<&str>,
    ) -> MolResult<()> {
        self.write_checked(frame, metadata)
    }

    fn finish(mut self) -> MolResult<WriteSummary> {
        if self.failed {
            return Err(MolError::io("H5MD writer is in a failed state"));
        }
        let (frames, particles) = self.state.take().map_or((0, 0), |state| {
            (state.position.frames, state.position.values.rows)
        });
        if let Some(file) = self.file.take() {
            file.close().map_err(|error| h5_error(error, "/"))?;
        }
        Ok(WriteSummary {
            format: Format::H5md,
            frames: frames as u64,
            particles,
        })
    }
}
