//! OpenMM serialized `System` XML support for the declared M04 subset.

mod reader;
mod writer;

pub use reader::{OpenMMReadOptions, OpenMMSystem, OpenMMSystemReader};
pub use writer::OpenMMSystemWriter;
