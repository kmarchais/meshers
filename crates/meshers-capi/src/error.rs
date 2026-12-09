//! Status codes, the per-thread error message and the panic barrier.
use std::cell::RefCell;
use std::ffi::{CString, c_char};
use std::panic::{AssertUnwindSafe, catch_unwind};

/// `meshers_status`: a C enumeration, passed as a 32-bit integer.
pub type meshers_status = u32;
pub const MESHERS_OK: meshers_status = 0;
pub const MESHERS_INVALID_ARGUMENT: meshers_status = 1;
pub const MESHERS_GENERATION_FAILED: meshers_status = 2;
pub const MESHERS_CANCELLED: meshers_status = 3;
pub const MESHERS_IO_ERROR: meshers_status = 4;
pub const MESHERS_UNSUPPORTED: meshers_status = 5;
pub const MESHERS_PANIC: meshers_status = 6;

/// A failed call: the status it returns and the message it leaves.
#[derive(Debug)]
pub(crate) struct Failure {
    pub status: meshers_status,
    pub message: String,
}

pub(crate) type Outcome<T = ()> = Result<T, Failure>;

impl Failure {
    pub fn new(status: meshers_status, message: impl Into<String>) -> Self {
        Self {
            status,
            message: message.into(),
        }
    }
    pub fn invalid(message: impl Into<String>) -> Self {
        Self::new(MESHERS_INVALID_ARGUMENT, message)
    }
    pub fn unsupported(message: impl Into<String>) -> Self {
        Self::new(MESHERS_UNSUPPORTED, message)
    }
    pub fn failed(message: impl Into<String>) -> Self {
        Self::new(MESHERS_GENERATION_FAILED, message)
    }
}

impl From<meshers_core::MeshingError> for Failure {
    fn from(error: meshers_core::MeshingError) -> Self {
        match error {
            meshers_core::MeshingError::InvalidOptions(message) => Self::invalid(message),
            meshers_core::MeshingError::GenerationFailed(message) => Self::failed(message),
        }
    }
}

impl From<meshers_io::Error> for Failure {
    fn from(error: meshers_io::Error) -> Self {
        let message = error.to_string();
        match error {
            meshers_io::Error::Io(_) => Self::new(MESHERS_IO_ERROR, message),
            meshers_io::Error::Unsupported(_) => Self::unsupported(message),
            meshers_io::Error::InvalidMesh(_) => Self::invalid(message),
        }
    }
}

thread_local! {
    static LAST_ERROR: RefCell<CString> = RefCell::new(CString::default());
}

fn record(message: &str) {
    let text = CString::new(message.replace('\0', " ")).unwrap_or_default();
    // The slot is gone while the thread shuts down; the message is then dropped.
    let _ = LAST_ERROR.try_with(|slot| *slot.borrow_mut() = text);
}

fn panic_message(payload: Box<dyn std::any::Any + Send>) -> String {
    let message = payload
        .downcast_ref::<&str>()
        .map(|text| (*text).to_string())
        .or_else(|| payload.downcast_ref::<String>().cloned())
        .unwrap_or_else(|| "no message".into());
    // Dropping a payload may run foreign code that panics again; leak it instead.
    std::mem::forget(payload);
    message
}

/// Run the body of a function that returns a status. Failures leave their message
/// for `meshers_last_error`, and a panic becomes `MESHERS_PANIC`.
pub(crate) fn guard(body: impl FnOnce() -> Outcome) -> meshers_status {
    match catch_unwind(AssertUnwindSafe(body)) {
        Ok(Ok(())) => MESHERS_OK,
        Ok(Err(failure)) => {
            record(&failure.message);
            failure.status
        }
        Err(payload) => {
            record(&format!("internal error: {}", panic_message(payload)));
            MESHERS_PANIC
        }
    }
}

/// Run the body of a function that returns a value, with `fallback` after a panic.
pub(crate) fn shield<T>(fallback: T, body: impl FnOnce() -> T) -> T {
    match catch_unwind(AssertUnwindSafe(body)) {
        Ok(value) => value,
        Err(payload) => {
            record(&format!("internal error: {}", panic_message(payload)));
            fallback
        }
    }
}

/// Message of the last failure on this thread; empty when there was none.
#[unsafe(no_mangle)]
pub extern "C" fn meshers_last_error() -> *const c_char {
    shield(c"".as_ptr(), || {
        LAST_ERROR
            .try_with(|slot| slot.borrow().as_ptr())
            .unwrap_or(c"".as_ptr())
    })
}

#[cfg(test)]
pub(crate) fn last_error() -> String {
    // SAFETY: `meshers_last_error` returns a NUL-terminated string that stays
    // valid until the next call on this thread.
    unsafe { std::ffi::CStr::from_ptr(meshers_last_error()) }
        .to_string_lossy()
        .into_owned()
}
