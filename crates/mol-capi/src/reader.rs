//! Sequential trajectory reading.

use std::ffi::c_char;
use std::sync::Arc;

use molecular_sdk::{
    detect_trajectory_format, open_trajectory, AltLocPolicy, Frame, MolError, MolResult,
    ReadStatus, TrajectoryReadOptions, TrajectoryReader, XyzUnit,
};

use crate::error::{argument, guard};
use crate::frame::mol_frame;
use crate::structure::{metadata_of, mol_structure};
use crate::{clear, handle, handle_mut, path_argument, release, store};

pub const MOL_UNIT_UNSPECIFIED: i32 = 0;
pub const MOL_UNIT_ANGSTROM: i32 = 1;
pub const MOL_UNIT_NANOMETRE: i32 = 2;

pub const MOL_ALTLOC_REJECT: i32 = 0;
pub const MOL_ALTLOC_HIGHEST: i32 = 1;

/// Extensible through `struct_size`: later versions only append fields.
#[allow(non_camel_case_types)]
#[repr(C)]
#[derive(Clone, Copy)]
pub struct mol_read_options {
    pub struct_size: usize,
    pub xyz_unit: i32,
    /// `MOL_ALTLOC_*`, or the ASCII code of a conformer label.
    pub altloc: i32,
}

#[allow(non_camel_case_types)]
pub struct mol_reader {
    reader: Box<dyn TrajectoryReader + Send>,
    /// Last frame handed out; its buffers are reused once nobody holds it.
    buffer: Arc<Frame>,
}

pub(crate) fn unit_argument(unit: i32) -> MolResult<Option<XyzUnit>> {
    match unit {
        MOL_UNIT_UNSPECIFIED => Ok(None),
        MOL_UNIT_ANGSTROM => Ok(Some(XyzUnit::Angstrom)),
        MOL_UNIT_NANOMETRE => Ok(Some(XyzUnit::Nanometre)),
        _ => Err(argument("unknown XYZ unit")),
    }
}

/// # Safety
/// `options` must be null or valid for reading.
pub(crate) unsafe fn read_options(
    options: *const mol_read_options,
) -> MolResult<TrajectoryReadOptions> {
    // SAFETY: forwarded from the caller.
    let Some(options) = (unsafe { options.as_ref() }) else {
        return Ok(TrajectoryReadOptions::default());
    };
    if options.struct_size < size_of::<mol_read_options>() {
        return Err(argument("mol_read_options.struct_size is not set"));
    }
    let alternate_locations = match options.altloc {
        MOL_ALTLOC_REJECT => AltLocPolicy::default(),
        MOL_ALTLOC_HIGHEST => AltLocPolicy::HighestOccupancy,
        label => match u8::try_from(label) {
            Ok(label) if label.is_ascii_graphic() => AltLocPolicy::Label(char::from(label)),
            _ => return Err(argument("unknown alternate-location choice")),
        },
    };
    Ok(TrajectoryReadOptions {
        xyz_unit: unit_argument(options.xyz_unit)?,
        alternate_locations,
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_reader_open(
    path: *const c_char,
    options: *const mol_read_options,
    out: *mut *mut mol_reader,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a terminated string.
        let path = unsafe { path_argument(path) }?;
        // SAFETY: the header requires null or initialized options.
        let options = unsafe { read_options(options) }?;
        let format = detect_trajectory_format(&path)?;
        let reader = mol_reader {
            reader: open_trajectory(&path, format, &options)?,
            buffer: Arc::new(Frame::empty()),
        };
        // SAFETY: `out` was checked by `clear`.
        unsafe { store(out, reader) };
        Ok(())
    })
}

/// Reads the next frame. `*out` is null at the end of the trajectory.
#[no_mangle]
pub unsafe extern "C" fn mol_reader_next(reader: *mut mol_reader, out: *mut *mut mol_frame) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle used by one thread.
        let reader = unsafe { handle_mut(reader, "reader") }?;
        // A frame that is still in use must never change, so a new buffer
        // replaces it.
        if Arc::get_mut(&mut reader.buffer).is_none() {
            reader.buffer = Arc::new(Frame::empty());
        }
        let buffer = Arc::get_mut(&mut reader.buffer)
            .ok_or_else(|| MolError::invalid("the frame buffer is unexpectedly shared"))?;
        match reader.reader.read_into(buffer)? {
            ReadStatus::Ready => {
                let frame = Arc::clone(&reader.buffer);
                // SAFETY: `out` was checked by `clear`.
                unsafe { store(out, mol_frame { frame }) };
                Ok(())
            }
            ReadStatus::End => Ok(()),
            ReadStatus::Truncated => Err(reader.reader.last_diagnostic().map_or_else(
                || MolError::invalid("the trajectory is truncated"),
                |diagnostic| MolError::diagnostic(diagnostic.clone()),
            )),
        }
    })
}

/// Moves past up to `count` frames without returning them.
#[no_mangle]
pub unsafe extern "C" fn mol_reader_skip(
    reader: *mut mol_reader,
    count: u64,
    skipped: *mut u64,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a live handle used by one thread.
        let frames = unsafe { handle_mut(reader, "reader") }?
            .reader
            .skip_frames(count)?;
        if !skipped.is_null() {
            // SAFETY: non-null and writable according to the header.
            unsafe { skipped.write(frames) };
        }
        Ok(())
    })
}

/// Names of the atoms in the last frame read. `*out` is null when the format
/// stores none.
#[no_mangle]
pub unsafe extern "C" fn mol_reader_structure(
    reader: *const mol_reader,
    out: *mut *mut mol_structure,
) -> i32 {
    guard(|| {
        // SAFETY: the header requires a writable output pointer.
        unsafe { clear(out) }?;
        // SAFETY: the header requires a live handle.
        let reader = unsafe { handle(reader, "reader") }?;
        if let Some(metadata) = metadata_of(reader.reader.as_ref()) {
            // SAFETY: `out` was checked by `clear`.
            unsafe { store(out, mol_structure::new(metadata)) };
        }
        Ok(())
    })
}

#[no_mangle]
pub unsafe extern "C" fn mol_reader_free(reader: *mut mol_reader) {
    // SAFETY: the header requires a live handle that is not used again.
    unsafe { release(reader) };
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::status;
    use crate::frame::{mol_frame_free, mol_frame_positions};

    #[test]
    fn buffers_are_reused_only_when_nobody_holds_the_frame() {
        let path = std::ffi::CString::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/fixtures/run.xtc"
        ))
        .unwrap();
        let mut reader = std::ptr::null_mut();
        let mut frame = std::ptr::null_mut();
        // SAFETY: every pointer is valid and each handle is released once.
        unsafe {
            assert_eq!(
                mol_reader_open(path.as_ptr(), std::ptr::null(), &mut reader),
                status::OK
            );
            assert_eq!(mol_reader_next(reader, &mut frame), status::OK);
            let first = Arc::as_ptr(&(*reader).buffer);
            mol_frame_free(frame);
            assert_eq!(mol_reader_next(reader, &mut frame), status::OK);
            assert_eq!(Arc::as_ptr(&(*reader).buffer), first);

            let held = frame;
            let before = std::slice::from_raw_parts(mol_frame_positions(held), 36).to_vec();
            assert_eq!(mol_reader_next(reader, &mut frame), status::OK);
            assert_ne!(Arc::as_ptr(&(*reader).buffer), first);
            assert_eq!(
                std::slice::from_raw_parts(mol_frame_positions(held), 36),
                before
            );
            mol_frame_free(held);
            mol_frame_free(frame);
            mol_reader_free(reader);
        }
    }
}
