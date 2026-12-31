//! Molecular selection and editing operations.

pub mod geometry;
mod merge;
mod selection;
mod slice;
mod vocabulary;

pub use geometry::{
    center_of_geometry, center_of_mass, make_whole, perceive_bonds, rmsd, superpose,
    wrap_molecules, Connectivity, FrameUnwrapper, MoleculeCenter, RigidTransform, Superposition,
    UnwrapReport, WholeReport,
};
pub use merge::{
    ConflictPolicy, CrossInteractions, CrossLjOverride, MergeInput, MergeOptions, MergeOrigin,
    MergeReport, MergeResult, MergedSystem, SystemMerger, CELL_MATCH_TOLERANCE_NM,
};
pub use selection::{
    AtomRecord, MissingFieldPolicy, Selection, SelectionComparator, SelectionExpression,
    SelectionField, SelectionOptions, SelectionResult, SelectionSpan, SelectionValue,
};
pub use slice::{
    select_frame_atoms, BoundaryPolicy, DroppedTerms, SliceInput, SliceMappings, SliceOptions,
    SliceReport, SliceResult, SlicedSystem, SystemSlicer,
};
pub use vocabulary::{SelectionClass, SELECTION_VOCABULARY_VERSION};
