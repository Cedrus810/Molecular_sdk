//! Status codes and the per-thread error message.

use std::cell::RefCell;
use std::ffi::{c_char, CString};
use std::panic::{catch_unwind, AssertUnwindSafe};

use molecular_sdk::{Diagnostic, DiagnosticCode, MolError, MolResult};

/// Status values; the nonzero ones follow the exit codes of the `mol` CLI.
pub mod status {
    pub const OK: i32 = 0;
    pub const ARGUMENT: i32 = 2;
    pub const DATA: i32 = 3;
    pub const UNSUPPORTED: i32 = 4;
    pub const IO: i32 = 5;
    pub const PANIC: i32 = 6;
}

/// Marks errors caused by the call itself rather than by file content.
const ARGUMENT_FIELD: &str = "c-abi-argument";

struct LastError {
    message: CString,
    json: CString,
}

thread_local! {
    static LAST_ERROR: RefCell<Option<LastError>> = const { RefCell::new(None) };
}

pub(crate) fn argument(message: impl Into<String>) -> MolError {
    MolError::diagnostic(
        Diagnostic::error(DiagnosticCode::InvalidData, message).with_field(ARGUMENT_FIELD),
    )
}

/// C strings end at the first NUL, so embedded ones are removed.
pub(crate) fn c_string(text: &str) -> CString {
    CString::new(text.replace('\0', "")).unwrap_or_default()
}

fn status_of(error: &MolError) -> i32 {
    match error {
        MolError::Diagnostic { diagnostic }
            if diagnostic.field.as_deref() == Some(ARGUMENT_FIELD) =>
        {
            status::ARGUMENT
        }
        MolError::Diagnostic { .. } | MolError::InvalidData { .. } | MolError::AtPath { .. } => {
            status::DATA
        }
        MolError::Unsupported(_) => status::UNSUPPORTED,
        MolError::Io(_) => status::IO,
    }
}

fn remember(message: &str, details: Option<&MolError>) {
    let json = match details {
        Some(MolError::Diagnostic { diagnostic }) => serde_json::to_string(diagnostic),
        _ => serde_json::to_string(&serde_json::json!({ "message": message })),
    }
    .unwrap_or_else(|_| "{}".to_owned());
    LAST_ERROR.with(|last| {
        *last.borrow_mut() = Some(LastError {
            message: c_string(message),
            json: c_string(&json),
        });
    });
}

/// Runs the body of an exported function and converts its outcome.
pub(crate) fn guard(body: impl FnOnce() -> MolResult<()>) -> i32 {
    match catch_unwind(AssertUnwindSafe(body)) {
        Ok(Ok(())) => status::OK,
        Ok(Err(error)) => {
            remember(&error.to_string(), Some(&error));
            status_of(&error)
        }
        Err(payload) => {
            let detail = payload
                .downcast_ref::<&str>()
                .map(|text| (*text).to_owned())
                .or_else(|| payload.downcast_ref::<String>().cloned())
                .unwrap_or_default();
            remember(&format!("internal error: {detail}"), None);
            status::PANIC
        }
    }
}

/// Message of the last failure on this thread, or null. Valid until the next
/// failure on the same thread.
#[no_mangle]
pub extern "C" fn mol_last_error() -> *const c_char {
    LAST_ERROR.with(|last| {
        last.borrow()
            .as_ref()
            .map_or(std::ptr::null(), |error| error.message.as_ptr())
    })
}

/// The same failure as a JSON object with source positions when known.
#[no_mangle]
pub extern "C" fn mol_last_error_json() -> *const c_char {
    LAST_ERROR.with(|last| {
        last.borrow()
            .as_ref()
            .map_or(std::ptr::null(), |error| error.json.as_ptr())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn panics_become_a_status_and_a_message() {
        assert_eq!(guard(|| panic!("boom {}", 1)), status::PANIC);
        // SAFETY: the pointer comes from the call above on this thread.
        let message = unsafe { std::ffi::CStr::from_ptr(mol_last_error()) };
        assert_eq!(message.to_str().unwrap(), "internal error: boom 1");
    }

    #[test]
    fn statuses_separate_misuse_from_bad_files() {
        assert_eq!(guard(|| Err(argument("x"))), status::ARGUMENT);
        assert_eq!(guard(|| Err(MolError::invalid("x"))), status::DATA);
        assert_eq!(
            guard(|| Err(MolError::unsupported("x"))),
            status::UNSUPPORTED
        );
        assert_eq!(guard(|| Err(MolError::io("a\0b"))), status::IO);
        // SAFETY: the pointer comes from the call above on this thread.
        let message = unsafe { std::ffi::CStr::from_ptr(mol_last_error()) };
        assert_eq!(message.to_str().unwrap(), "ab");
        std::thread::spawn(|| assert!(mol_last_error().is_null()))
            .join()
            .unwrap();
    }
}
