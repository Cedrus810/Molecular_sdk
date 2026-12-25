//! Molecular selection and editing operations.

mod selection;
mod slice;

pub use selection::{
    MissingFieldPolicy, Selection, SelectionComparator, SelectionExpression, SelectionField,
    SelectionOptions, SelectionResult, SelectionSpan, SelectionValue, SELECTION_VOCABULARY_VERSION,
};
pub use slice::{
    BoundaryPolicy, DroppedTerms, SliceInput, SliceMappings, SliceOptions, SliceReport,
    SliceResult, SlicedSystem, SystemSlicer,
};
