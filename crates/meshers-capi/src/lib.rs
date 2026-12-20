//! C interface of Meshers.
//!
//! The contract is `include/meshers.h`: every `extern "C"` function below has its
//! declaration there, with the same name, argument order and types. The header is
//! written by hand and is the reference; this crate follows it.
//!
//! Rules every function keeps:
//!
//! - The body runs inside `catch_unwind`, so no panic crosses the boundary: it
//!   becomes `MESHERS_PANIC`. This needs the default `panic = "unwind"`.
//! - Pointers and sizes are checked before anything is read or written.
//! - A failure leaves a message for `meshers_last_error`, per thread.
//! - Option structs are read up to the `struct_size` the caller wrote, over the
//!   defaults of this build.
//!
//! The names keep the C spelling so that they read the same on both sides.
#![allow(non_camel_case_types)]
// The safety contract of each function is the one the header states for its
// arguments: valid pointers, sizes that match, live handles. A `# Safety` section
// on every function would repeat it some fifty times.
#![allow(clippy::missing_safety_doc)]
// Handles are pointers to Rust objects that C never looks into: the header
// declares them as incomplete structs. The lint checks the pointee of a pointer
// and would ask for `repr(C)` on types whose layout is none of the caller's
// business. Structs that do cross by value or by content are `repr(C)` and
// checked against the header by the layout test.
#![allow(improper_ctypes_definitions)]

mod agent;
mod error;
mod ffi;
mod field;
mod mesh;
mod metrics;
mod monitor;
mod particles;
mod patches;
mod surface;
mod volume;

#[cfg(test)]
mod tests;

pub use agent::*;
pub use error::*;
pub use field::{
    MESHERS_NO_ID, meshers_callback_field, meshers_callback_field_init, meshers_field,
    meshers_field_fn, meshers_field_free, meshers_field_from_callback,
};
pub use mesh::*;
pub use metrics::{meshers_surface_metrics, meshers_surface_metrics_compute};
pub use monitor::{meshers_monitor, meshers_monitor_fn};
pub use particles::*;
pub use patches::meshers_remesh_patches;
pub use surface::*;
pub use volume::*;

use std::ffi::c_char;

/// `MESHERS_ABI_VERSION` of the header this build implements.
pub const MESHERS_ABI_VERSION: u32 = 2;

/// ABI version of the library.
#[unsafe(no_mangle)]
pub extern "C" fn meshers_abi_version() -> u32 {
    MESHERS_ABI_VERSION
}

/// Library version, `major.minor.patch`.
#[unsafe(no_mangle)]
pub extern "C" fn meshers_version() -> *const c_char {
    concat!(env!("CARGO_PKG_VERSION"), "\0").as_ptr().cast()
}
