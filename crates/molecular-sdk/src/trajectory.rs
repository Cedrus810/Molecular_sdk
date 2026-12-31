//! Opening and writing trajectory files of any supported format by path.

use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Read};
use std::path::Path;

use std::collections::{HashMap, HashSet};

use mol_core::{Frame, MolError, MolResult, NewAtom, Structure, StructureBuilder};
use mol_io::{
    detect_format, AltLocPolicy, Capabilities, DcdReader, DcdWriter, Format, GroReader, GroWriter,
    H5mdPrecision, H5mdReader, H5mdWriter, MetadataBond, MmcifReader, MmcifWriter, NetcdfReader,
    ParticleMetadata, PdbReader, PdbWriter, StructureMetadata, TrajectoryReader, TrajectoryWriter,
    TrrPrecision, TrrReader, TrrWriter, WriteSummary, XtcReader, XtcWriter, XyzReader, XyzUnit,
    XyzWriter,
};
use mol_ops::{AtomRecord, Selection, SelectionOptions, SelectionResult};

/// Choices that some formats need in order to be read.
#[derive(Debug, Clone, Copy, Default)]
pub struct TrajectoryReadOptions {
    /// Required for XYZ, which does not define its unit.
    pub xyz_unit: Option<XyzUnit>,
    pub alternate_locations: AltLocPolicy,
}

/// Choices that some formats need in order to be written.
#[derive(Debug, Clone, Copy)]
pub struct TrajectoryWriteOptions {
    /// Required for XYZ.
    pub xyz_unit: Option<XyzUnit>,
    /// Quantization steps per nm.
    pub xtc_precision: f32,
    pub trr_precision: TrrPrecision,
    /// Double keeps every value; GROMACS reads only single.
    pub h5md_precision: H5mdPrecision,
}

impl Default for TrajectoryWriteOptions {
    /// Uses the precision GROMACS writes by default, and full precision in H5MD.
    fn default() -> Self {
        Self {
            xyz_unit: None,
            xtc_precision: 1000.0,
            trr_precision: TrrPrecision::Single,
            h5md_precision: H5mdPrecision::Double,
        }
    }
}

fn open_error(path: &Path, error: &std::io::Error) -> MolError {
    MolError::io(format!("cannot open {}: {error}", path.display()))
}

fn missing_unit() -> MolError {
    MolError::invalid("XYZ requires an explicit length unit")
}

/// Identifies a trajectory file from its extension and first bytes.
pub fn detect_trajectory_format(path: &Path) -> MolResult<Format> {
    let mut file = File::open(path).map_err(|error| open_error(path, &error))?;
    let mut prefix = Vec::with_capacity(4096);
    file.by_ref()
        .take(4096)
        .read_to_end(&mut prefix)
        .map_err(|error| open_error(path, &error))?;
    detect_format(path.extension().and_then(|value| value.to_str()), &prefix)
}

/// Opens a trajectory for sequential reading.
pub fn open_trajectory(
    path: &Path,
    format: Format,
    options: &TrajectoryReadOptions,
) -> MolResult<Box<dyn TrajectoryReader + Send>> {
    if format == Format::H5md {
        return Ok(Box::new(H5mdReader::new(path)?));
    }
    let file = BufReader::new(File::open(path).map_err(|error| open_error(path, &error))?);
    Ok(match format {
        Format::Xyz => Box::new(XyzReader::new(
            file,
            options.xyz_unit.ok_or_else(missing_unit)?,
        )),
        Format::Pdb => {
            Box::new(PdbReader::new(file).with_alternate_locations(options.alternate_locations))
        }
        Format::Mmcif => {
            Box::new(MmcifReader::new(file).with_alternate_locations(options.alternate_locations))
        }
        Format::Gro => Box::new(GroReader::new(file)),
        Format::Xtc => Box::new(XtcReader::new(file)),
        Format::Trr => Box::new(TrrReader::new(file)),
        Format::Dcd => Box::new(DcdReader::new(file)),
        Format::Netcdf => Box::new(NetcdfReader::new(file)?),
        Format::H5md => return Err(MolError::unsupported("unsupported input format")),
    })
}

/// A writer for any supported trajectory format.
pub enum TrajectoryFileWriter {
    Xyz(XyzWriter<BufWriter<File>>),
    Pdb(PdbWriter<BufWriter<File>>),
    Mmcif(MmcifWriter<BufWriter<File>>),
    Gro(GroWriter<BufWriter<File>>),
    Xtc(XtcWriter<BufWriter<File>>),
    Trr(TrrWriter<BufWriter<File>>),
    Dcd(DcdWriter<BufWriter<File>>),
    H5md(Box<H5mdWriter>),
}

macro_rules! each_writer {
    ($self:expr, $writer:ident => $body:expr) => {
        match $self {
            Self::Xyz($writer) => $body,
            Self::Pdb($writer) => $body,
            Self::Mmcif($writer) => $body,
            Self::Gro($writer) => $body,
            Self::Xtc($writer) => $body,
            Self::Trr($writer) => $body,
            Self::Dcd($writer) => $body,
            Self::H5md($writer) => $body,
        }
    };
}

impl TrajectoryFileWriter {
    /// Creates a new file; an existing file is never replaced.
    ///
    /// A failed or unfinished write leaves a partial file behind, so write to
    /// a temporary path when readers may be watching the destination.
    pub fn create(
        path: &Path,
        format: Format,
        options: &TrajectoryWriteOptions,
    ) -> MolResult<Self> {
        if format == Format::Xyz && options.xyz_unit.is_none() {
            return Err(missing_unit());
        }
        if format == Format::H5md {
            let writer = H5mdWriter::new(path)?.with_precision(options.h5md_precision);
            return Ok(Self::H5md(Box::new(writer)));
        }
        if format == Format::Netcdf {
            return Err(MolError::unsupported("AMBER NetCDF files can only be read"));
        }
        let file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .map_err(|error| MolError::io(format!("cannot create {}: {error}", path.display())))?;
        let file = BufWriter::new(file);
        Ok(match format {
            Format::Xyz => Self::Xyz(XyzWriter::new(
                file,
                options.xyz_unit.ok_or_else(missing_unit)?,
            )),
            Format::Pdb => Self::Pdb(PdbWriter::new(file)),
            Format::Mmcif => Self::Mmcif(MmcifWriter::new(file)),
            Format::Gro => Self::Gro(GroWriter::new(file)),
            Format::Xtc => Self::Xtc(XtcWriter::new(file, options.xtc_precision)),
            Format::Trr => Self::Trr(TrrWriter::new(file, options.trr_precision)),
            Format::Dcd => Self::Dcd(DcdWriter::new(file)),
            Format::H5md | Format::Netcdf => {
                return Err(MolError::unsupported("unsupported output format"))
            }
        })
    }
}

impl TrajectoryWriter for TrajectoryFileWriter {
    fn capabilities(&self) -> Capabilities {
        each_writer!(self, writer => writer.capabilities())
    }

    fn write_frame(&mut self, frame: &Frame) -> MolResult<()> {
        each_writer!(self, writer => writer.write_frame(frame))
    }

    fn write_frame_with_metadata(
        &mut self,
        frame: &Frame,
        names: Option<&[String]>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        each_writer!(self, writer => writer.write_frame_with_metadata(frame, names, comment))
    }

    fn write_frame_with_structure_metadata(
        &mut self,
        frame: &Frame,
        metadata: Option<&StructureMetadata>,
        comment: Option<&str>,
    ) -> MolResult<()> {
        each_writer!(
            self,
            writer => writer.write_frame_with_structure_metadata(frame, metadata, comment)
        )
    }

    fn finish(self) -> MolResult<WriteSummary> {
        each_writer!(self, writer => writer.finish())
    }
}

/// Evaluates a selection on the particle metadata of a structure file.
pub fn select_particles(
    selection: &Selection,
    metadata: &StructureMetadata,
    options: SelectionOptions,
) -> MolResult<SelectionResult> {
    selection.evaluate_records(
        metadata.particles.iter().map(|particle| AtomRecord {
            name: &particle.name,
            element: particle.element.as_deref(),
            residue_name: particle.residue_name.as_deref(),
            residue_number: particle.residue_number,
            chain: particle.chain_id.as_deref(),
            serial: particle.source_number,
        }),
        options,
    )
}

/// Describes a [`Structure`] in the form that text writers accept.
pub fn structure_metadata(structure: &Structure) -> StructureMetadata {
    StructureMetadata {
        particles: structure
            .atoms
            .iter()
            .map(|atom| {
                let residue = atom
                    .residue
                    .and_then(|index| structure.residues.get(index.index()));
                let chain = atom
                    .chain
                    .and_then(|index| structure.chains.get(index.index()));
                ParticleMetadata {
                    name: atom.name.clone(),
                    element: atom.element.clone(),
                    residue_name: residue.map(|residue| residue.name.clone()),
                    residue_number: residue.and_then(|residue| residue.source_number),
                    insertion_code: None,
                    chain_id: chain.map(|chain| chain.name.clone()),
                    source_number: atom.source_number,
                    formal_charge: atom.formal_charge,
                    canonical: None,
                }
            })
            .collect(),
        bonds: structure
            .bonds
            .iter()
            .map(|bond| MetadataBond {
                first: bond.first.index(),
                second: bond.second.index(),
                order: bond.order,
            })
            .collect(),
    }
}

/// Builds a [`Structure`] from what a text format records about its particles.
///
/// A residue continues while its chain, number, insertion code, and name stay the
/// same. Numbers that repeat, as in files that wrap them, are left out.
pub fn structure_from_metadata(metadata: &StructureMetadata) -> MolResult<Structure> {
    let mut structure = StructureBuilder::new();
    let mut chains = HashMap::new();
    let mut residue_numbers = HashSet::new();
    let mut atom_numbers = HashSet::new();
    let mut previous = None;
    let mut atoms = Vec::with_capacity(metadata.particles.len());
    for particle in &metadata.particles {
        let chain = match &particle.chain_id {
            Some(name) => Some(match chains.get(name) {
                Some(chain) => *chain,
                None => {
                    let chain = structure.add_chain(name.clone(), None)?;
                    chains.insert(name.clone(), chain);
                    chain
                }
            }),
            None => None,
        };
        let key = (
            chain,
            particle.residue_number,
            particle.insertion_code,
            particle.residue_name.clone(),
        );
        let residue = match previous {
            Some((ref last, residue)) if *last == key => residue,
            _ => {
                let number = particle
                    .residue_number
                    .filter(|number| residue_numbers.insert((chain, *number)));
                let residue = particle
                    .residue_name
                    .as_ref()
                    .map(|name| structure.add_residue(name.clone(), number, chain))
                    .transpose()?;
                previous = Some((key, residue));
                residue
            }
        };
        let mut atom = NewAtom::new(particle.name.clone());
        atom.element.clone_from(&particle.element);
        atom.residue = residue;
        atom.chain = chain;
        atom.source_number = particle
            .source_number
            .filter(|number| atom_numbers.insert(*number));
        atom.formal_charge = particle.formal_charge;
        atoms.push(structure.add_atom(atom)?);
    }
    for bond in &metadata.bonds {
        let ends = [bond.first, bond.second].map(|index| atoms.get(index).copied());
        let [Some(first), Some(second)] = ends else {
            return Err(MolError::invalid("a bond refers to an unknown particle"));
        };
        structure.add_bond(first, second, bond.order)?;
    }
    Ok(structure.build())
}
