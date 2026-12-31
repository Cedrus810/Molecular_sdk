//! Streaming molecular I/O interfaces and format adapters.

#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]

mod altloc;
mod force_field_xml;
mod format;
mod smirnoff;
mod trajectory;

pub mod amber;
pub mod charmm;
pub mod chem;
pub mod dcd;
pub mod gro;
pub mod gromacs;
pub mod h5md;
pub mod mmcif;
pub mod netcdf;
pub mod openmm;
pub mod pdb;
pub mod trr;
pub mod xtc;
pub mod xyz;

pub use altloc::{AltLocChoice, AltLocPolicy};
pub use amber::{
    cell_from_lengths_angles, AmberCoordinates, AmberInpcrdReader, AmberInpcrdWriter,
    AmberReadOptions, AmberSystem, AmberSystemReader, AmberSystemWriter, AmberTopology,
    AmberTopologyReader, AmberTopologyWriter,
};
pub use charmm::{CharmmCrdReader, CharmmReadOptions, CharmmSystem, CharmmSystemReader};
pub use chem::{
    AtomChemistry, BondChemistry, BondStereo, DataItem, Mol2Reader, Mol2Writer, MoleculeFormat,
    MoleculeReader, MoleculeRecord, MoleculeWriteOptions, MoleculeWriter, Radical, RetainedText,
    SdfReader, SdfWriter,
};
pub use dcd::{DcdReader, DcdWriter};
pub use format::{detect_format, Format, StoredFields};
pub use gro::{GroReader, GroWriter};
pub use gromacs::{
    GromacsDihedralTable, GromacsMdp, GromacsPositionRestraint, GromacsReadOptions,
    GromacsRestraintPotential, GromacsSystem, GromacsSystemWriter, GromacsTabulatedDihedral,
    GromacsTopology, GromacsTopologyReader, GromacsWriteSummary,
};
pub use h5md::{H5mdPrecision, H5mdReader, H5mdWriter};
pub use mmcif::{MmcifReadOptions, MmcifReader, MmcifWriter};
pub use netcdf::NetcdfReader;
pub use openmm::{
    OpenMMForceFieldReadOptions, OpenMMForceFieldReader, OpenMMReadOptions, OpenMMSystem,
    OpenMMSystemReader, OpenMMSystemWriter,
};
pub use pdb::{PdbReader, PdbWriter};
pub use smirnoff::{SmirnoffReadOptions, SmirnoffReader};
pub use trajectory::{
    CanonicalParticleIds, Capabilities, MetadataBond, ParticleMetadata, ReadStatus,
    StructureMetadata, TrajectoryReader, TrajectoryWriter, WriteSummary,
};
pub use trr::{TrrPrecision, TrrReader, TrrWriter};
pub use xtc::{XtcReader, XtcWriter};
pub use xyz::{XyzReader, XyzUnit, XyzWriter};
