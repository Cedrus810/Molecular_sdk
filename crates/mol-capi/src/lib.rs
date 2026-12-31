//! C ABI for Molecular SDK. The contract is documented in
//! `bindings/c/molecular_sdk.h`.
//!
//! Conventions shared by every function:
//!
//! - Failures return a nonzero status and store a message for the calling
//!   thread. Panics are caught and reported as [`status::PANIC`].
//! - Output pointers are written only on success, except that handle outputs
//!   are first set to null.
//! - Handles are created and released by this library only.

#![cfg_attr(test, allow(clippy::unwrap_used, clippy::expect_used))]
// The safety contract of every exported function is the C header.
#![allow(clippy::missing_safety_doc)]

mod convert;
mod dlpack;
mod error;
mod frame;
mod geometry;
mod reader;
mod structure;
mod system;
mod writer;

pub use convert::*;
pub use dlpack::*;
pub use error::*;
pub use frame::*;
pub use geometry::*;
pub use reader::*;
pub use structure::*;
pub use system::*;
pub use writer::*;

use std::ffi::{c_char, CStr};
use std::path::PathBuf;

use molecular_sdk::{MolError, MolResult};

/// Increased whenever an existing declaration changes incompatibly.
pub const MOL_ABI_VERSION: u32 = 1;

#[no_mangle]
pub extern "C" fn mol_abi_version() -> u32 {
    MOL_ABI_VERSION
}

#[no_mangle]
pub extern "C" fn mol_version() -> *const c_char {
    concat!(env!("CARGO_PKG_VERSION"), "\0").as_ptr().cast()
}

/// Reads a required UTF-8 argument.
///
/// # Safety
/// `text` must be null or a NUL-terminated string.
pub(crate) unsafe fn text_argument<'a>(text: *const c_char, name: &str) -> MolResult<&'a str> {
    if text.is_null() {
        return Err(error::argument(format!("{name} must not be null")));
    }
    // SAFETY: checked for null; the caller guarantees termination.
    unsafe { CStr::from_ptr(text) }
        .to_str()
        .map_err(|_| error::argument(format!("{name} must be UTF-8")))
}

/// # Safety
/// `path` must be null or a NUL-terminated string.
pub(crate) unsafe fn path_argument(path: *const c_char) -> MolResult<PathBuf> {
    // SAFETY: forwarded from the caller.
    unsafe { text_argument(path, "path") }.map(PathBuf::from)
}

/// Borrows a required handle.
///
/// # Safety
/// `handle` must be null or a live handle that is not mutated meanwhile.
pub(crate) unsafe fn handle<'a, T>(handle: *const T, name: &str) -> MolResult<&'a T> {
    // SAFETY: forwarded from the caller.
    unsafe { handle.as_ref() }.ok_or_else(|| error::argument(format!("{name} must not be null")))
}

/// # Safety
/// `handle` must be null or a live handle that nothing else uses meanwhile.
pub(crate) unsafe fn handle_mut<'a, T>(handle: *mut T, name: &str) -> MolResult<&'a mut T> {
    // SAFETY: forwarded from the caller.
    unsafe { handle.as_mut() }.ok_or_else(|| error::argument(format!("{name} must not be null")))
}

/// Borrows a caller array; a null pointer is allowed only for zero length.
///
/// # Safety
/// `data` must be null or valid for reading `length` elements.
pub(crate) unsafe fn array<'a, T>(data: *const T, length: usize, name: &str) -> MolResult<&'a [T]> {
    if length == 0 {
        return Ok(&[]);
    }
    if data.is_null() {
        return Err(error::argument(format!("{name} must not be null")));
    }
    if length > isize::MAX as usize / size_of::<T>() {
        return Err(error::argument(format!("{name} is too long")));
    }
    // SAFETY: non-null, in range, and valid according to the caller.
    Ok(unsafe { std::slice::from_raw_parts(data, length) })
}

/// Number of values in `particles` xyz triples.
pub(crate) fn vector_length(particles: usize) -> MolResult<usize> {
    particles
        .checked_mul(3)
        .ok_or_else(|| MolError::invalid("particle count overflows the coordinate array"))
}

/// Stores a new handle in an output pointer.
///
/// # Safety
/// `out` must be valid for writing.
pub(crate) unsafe fn store<T>(out: *mut *mut T, value: T) {
    // SAFETY: forwarded from the caller.
    unsafe { out.write(Box::into_raw(Box::new(value))) };
}

/// Copies an options struct that begins with its size. A caller built against an
/// older header passes fewer fields; the missing ones are zero.
///
/// # Safety
/// `options` must be null or point to as many readable bytes as its first field
/// says, and `T` must be a C struct for which zero bytes are valid.
pub(crate) unsafe fn sized_options<T>(
    options: *const T,
    minimum: usize,
    name: &str,
) -> MolResult<Option<T>> {
    if options.is_null() {
        return Ok(None);
    }
    // SAFETY: the first field is the size according to the caller.
    let size = unsafe { options.cast::<usize>().read() };
    if size < minimum {
        return Err(error::argument(format!("{name}.struct_size is not set")));
    }
    let mut copy = std::mem::MaybeUninit::<T>::zeroed();
    // SAFETY: both sides hold at least this many bytes, and zero bytes are valid
    // for the rest.
    unsafe {
        std::ptr::copy_nonoverlapping(
            options.cast::<u8>(),
            copy.as_mut_ptr().cast::<u8>(),
            size.min(size_of::<T>()),
        );
        Ok(Some(copy.assume_init()))
    }
}

/// Checks an output pointer and clears it.
///
/// # Safety
/// `out` must be null or valid for writing.
pub(crate) unsafe fn clear<T>(out: *mut *mut T) -> MolResult<()> {
    if out.is_null() {
        return Err(error::argument("output pointer must not be null"));
    }
    // SAFETY: non-null and writable according to the caller.
    unsafe { out.write(std::ptr::null_mut()) };
    Ok(())
}

/// Releases a handle created by [`store`]; null is ignored.
///
/// # Safety
/// `handle` must be null or a live handle that is never used again.
pub(crate) unsafe fn release<T>(handle: *mut T) {
    if !handle.is_null() {
        // SAFETY: created by `Box::into_raw` in `store` and released once.
        let value = unsafe { Box::from_raw(handle) };
        let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| drop(value)));
    }
}
