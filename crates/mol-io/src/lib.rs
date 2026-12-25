//! Streaming molecular I/O interfaces and format adapters.

#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]

mod format;
mod trajectory;

pub mod amber;
pub mod gro;
pub mod gromacs;
pub mod h5md;
pub mod openmm;
pub mod pdb;
pub mod xtc;
pub mod xyz;

pub use amber::{
    AmberCoordinates, AmberInpcrdReader, AmberInpcrdWriter, AmberReadOptions, AmberSystem,
    AmberSystemReader, AmberSystemWriter, AmberTopology, AmberTopologyReader, AmberTopologyWriter,
};
pub use format::{detect_format, Format};
pub use gro::{GroReader, GroWriter};
pub use gromacs::{
    GromacsMdp, GromacsReadOptions, GromacsSystem, GromacsSystemWriter, GromacsTopology,
    GromacsTopologyReader, GromacsWriteSummary,
};
pub use h5md::{H5mdReader, H5mdWriter};
pub use openmm::{OpenMMReadOptions, OpenMMSystem, OpenMMSystemReader, OpenMMSystemWriter};
pub use pdb::{AltLocChoice, AltLocPolicy, PdbReader, PdbWriter};
pub use trajectory::{
    Capabilities, MetadataBond, ParticleMetadata, ReadStatus, StructureMetadata, TrajectoryReader,
    TrajectoryWriter, WriteSummary,
};
pub use xtc::{XtcReader, XtcWriter};
pub use xyz::{XyzReader, XyzUnit, XyzWriter};
