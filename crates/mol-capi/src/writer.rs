//! Trajectory writing.

use std::ffi::c_char;

use molecular_sdk::{
    detect_format, MolError, MolResult, TrajectoryFileWriter, TrajectoryWriteOptions,
    TrajectoryWriter, TrrPrecision,
};

use crate::error::{argument, guard};
use crate::frame::mol_frame;
use crate::reader::unit_argument;
use crate::structure::mol_structure;
use crate::{clear, handle, handle_mut, path_argument, release, store};

/// Extensible through `struct_size`: later versions only append fields.
#[allow(non_camel_case_types)]
#[repr(C)]
#[derive(Clone, Copy)]
pub struct mol_write_options {
    pub struct_size: usize,
    pub xyz_unit: i32,
    /// Quantization steps per nm; zero selects 1000.
    pub xtc_precision: f32,
    pub trr_double: bool,
}

#[allow(non_camel_case_types)]
pub struct mol_writer {
    /// `None` after finishing.
    writer: Option<TrajectoryFileWriter>,
}

/// # Safety
/// `options` must be null or valid for reading.
unsafe fn write_options(options: *const mol_write_options) -> MolResult<TrajectoryWriteOptions> {
    let defaults = TrajectoryWriteOptions::default();
    // SAFETY: forwarded from the caller.
    let Some(options) = (unsafe { options.as_ref() }) else {
        return Ok(defaults);
    };
    if options.struct_size < size_of::<mol_write_options>() {
        return Err(argument("mol_write_options.struct_size is not set"));
    }
    Ok(TrajectoryWriteOptions {
        xyz_unit: unit_argument(options.xyz_unit)?,
        xtc_precision: if options.xtc_precision == 0.0 {
            defaults.xtc_precision
        } else {
            options.xtc_precision
        },
        trr_precision: if options.trr_double {
            TrrPrecision::Double
        } else {
            TrrPrecision::Single
        },
        ..defaults
    })
}

/// Creates a new file whose format follows from its extension.
#[no_mangle]
pub unsafe extern "C" fn mol_writer_create(
    path: *const c_char,
    options: *const mol_write_options,
    out: *mut *mut mol_writer,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a terminated string.
        let path = unsafe { path_argument(path) }?;
        // SAFETY: the header requires null or initialized options.
        let options = unsafe { write_options(options) }?;
        let format = detect_format(path.extension().and_then(|value| value.to_str()), &[])?;
        let writer = Some(TrajectoryFileWriter::create(&path, format, &options)?);
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, mol_writer { writer }) };
        Ok(())
    })
}

/// `structure` may be null for formats without atom names.
#[no_mangle]
pub unsafe extern "C" fn mol_writer_write(
    writer: *mut mol_writer,
    frame: *const mol_frame,
    structure: *const mol_structure,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let writer = unsafe { handle_mut(writer, "writer") }?;
        // SAFETY: the header requires a live handle.
        let frame = &unsafe { handle(frame, "frame") }?.frame;
        // SAFETY: the header requires null or a live handle.
        let structure = unsafe { structure.as_ref() };
        let writer = writer
            .writer
            .as_mut()
            .ok_or_else(|| argument("the writer is already finished"))?;
        match structure {
            Some(structure) => {
                writer.write_frame_with_structure_metadata(frame, Some(&structure.metadata), None)
            }
            None => writer.write_frame(frame),
        }
    })
}

/// Completes the file. Until this succeeds the file must not be used.
#[no_mangle]
pub unsafe extern "C" fn mol_writer_finish(writer: *mut mol_writer, frames: *mut u64) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let writer = unsafe { handle_mut(writer, "writer") }?;
        let summary = writer
            .writer
            .take()
            .ok_or_else(|| argument("the writer is already finished"))?
            .finish()?;
        // SAFETY: the header requires null or a writable value.
        if let Some(frames) = unsafe { frames.as_mut() } {
            *frames = summary.frames;
        }
        Ok::<(), MolError>(())
    })
}

/// Releasing an unfinished writer leaves an incomplete file behind.
#[no_mangle]
pub unsafe extern "C" fn mol_writer_free(writer: *mut mol_writer) {
    // SAFETY: the header requires a live handle that is not used again.
    unsafe { release(writer) };
}
