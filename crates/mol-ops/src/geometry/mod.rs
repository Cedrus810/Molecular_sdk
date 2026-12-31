//! Numerical geometry: connectivity, periodic reconstruction, and alignment.

mod align;
mod bonds;
mod connectivity;
mod periodic;

pub use align::{
    center_of_geometry, center_of_mass, rmsd, superpose, RigidTransform, Superposition,
    DEGENERATE_ROTATION_GAP,
};
pub use bonds::perceive_bonds;
pub use connectivity::Connectivity;
pub use periodic::{
    make_whole, wrap_molecules, FrameUnwrapper, MoleculeCenter, UnwrapReport, WholeReport,
};
