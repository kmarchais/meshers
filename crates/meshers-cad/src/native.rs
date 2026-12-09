//! The native reader returns geometry and topology in the source file's face order.
use crate::Options;
use serde::Deserialize;
use serde_json::Value;
use std::ffi::{CStr, CString, c_char, c_int};
use std::path::Path;

#[repr(C)]
struct Controls {
    size: f64,
    chord_tolerance: f64,
    rim_growth: f64,
    tip_spacing: f64,
    tip_growth: f64,
    budget: usize,
    axial_layers: usize,
    order: usize,
}

#[cfg(not(feature = "wheel-bridge"))]
unsafe extern "C" {
    fn meshers_cad_read(
        path: *const c_char,
        iges: c_int,
        method: *const c_char,
        controls: &Controls,
        brep_path: *const c_char,
        result: &mut *mut c_char,
    ) -> c_int;
    fn meshers_cad_free(result: *mut c_char);
}

#[cfg(feature = "wheel-bridge")]
mod wheel {
    use super::{Controls, Path, c_char, c_int};
    use libloading::Library;
    use std::{
        path::PathBuf,
        sync::{Mutex, OnceLock},
    };

    type Read = unsafe extern "C" fn(
        *const c_char,
        c_int,
        *const c_char,
        &Controls,
        *const c_char,
        &mut *mut c_char,
    ) -> c_int;
    type Free = unsafe extern "C" fn(*mut c_char);

    struct Bridge {
        path: PathBuf,
        _library: Library,
        read: Read,
        free: Free,
    }

    // Keep OCCT and both C function pointers alive for the life of the process.
    static BRIDGE: OnceLock<Bridge> = OnceLock::new();
    static BRIDGE_INIT: Mutex<()> = Mutex::new(());

    /// Load the wheel's OCCT bridge before using `generate` or `gmsh_reference`.
    ///
    /// # Safety
    /// The library and its dependencies must be trusted, and its C ABI must
    /// match the bridge built alongside this crate.
    pub unsafe fn load_wheel_bridge(path: &Path) -> Result<(), String> {
        if !path.is_absolute() {
            return Err("CAD I/O: expected an absolute path to the CAD bridge".into());
        }
        if BRIDGE.get().is_none() {
            let _guard = BRIDGE_INIT
                .lock()
                .unwrap_or_else(|poisoned| poisoned.into_inner());
            if BRIDGE.get().is_none() {
                let load_error = |e| format!("CAD I/O: could not load {}: {e}", path.display());
                #[cfg(windows)]
                let library: Library = {
                    use libloading::os::windows::{
                        LOAD_LIBRARY_SEARCH_DEFAULT_DIRS, LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR, Library,
                    };
                    let flags = LOAD_LIBRARY_SEARCH_DEFAULT_DIRS | LOAD_LIBRARY_SEARCH_DLL_LOAD_DIR;
                    unsafe { Library::load_with_flags(path, flags) }
                        .map_err(load_error)?
                        .into()
                };
                #[cfg(not(windows))]
                let library = unsafe { Library::new(path) }.map_err(load_error)?;
                // SAFETY: The caller guarantees the ABI, and Bridge owns the loaded library.
                let read = *unsafe { library.get(b"meshers_cad_read\0") }.map_err(load_error)?;
                let free = *unsafe { library.get(b"meshers_cad_free\0") }.map_err(load_error)?;
                let _ = BRIDGE.set(Bridge {
                    path: path.into(),
                    _library: library,
                    read,
                    free,
                });
            }
        }
        let bridge = BRIDGE.get().expect("bridge initialized");
        if bridge.path != path {
            return Err(format!(
                "CAD I/O: CAD bridge already loaded from {}",
                bridge.path.display()
            ));
        }
        Ok(())
    }

    pub(super) fn functions() -> Result<(Read, Free), String> {
        let bridge = BRIDGE
            .get()
            .ok_or("CAD I/O: wheel bridge has not been loaded")?;
        Ok((bridge.read, bridge.free))
    }
}

#[cfg(feature = "wheel-bridge")]
pub use wheel::load_wheel_bridge;

#[derive(Deserialize)]
pub(crate) struct Import {
    pub data: Value,
    pub repair: Option<Value>,
}

fn c_path(path: &Path) -> Result<CString, String> {
    // OS-native bytes on Unix, UTF-8 for OCCT's Windows filename API.
    #[cfg(unix)]
    let bytes = std::os::unix::ffi::OsStrExt::as_bytes(path.as_os_str());
    #[cfg(not(unix))]
    let bytes = path
        .to_str()
        .ok_or("CAD I/O: expected a Unicode path")?
        .as_bytes();
    CString::new(bytes).map_err(|_| "CAD I/O: path contains a null byte".into())
}

pub(crate) fn read(path: &Path, o: &Options, brep: Option<&Path>) -> Result<Import, String> {
    let (tip_spacing, tip_growth) = o.reentrant_sizing.unwrap_or_default();
    let controls = Controls {
        size: o.size,
        chord_tolerance: o.chord_tolerance.unwrap_or_default(),
        rim_growth: o.rim_growth.unwrap_or_default(),
        tip_spacing,
        tip_growth,
        budget: o.max_tetrahedra,
        axial_layers: o.axial_layers.unwrap_or_default(),
        order: o.order,
    };
    call(path, o.method.as_ref(), &controls, brep)
}

/// Tessellate every face of the solid with a chord of `deflection` millimetres.
pub(crate) fn tessellate(path: &Path, deflection: f64) -> Result<Import, String> {
    let controls = Controls {
        size: deflection,
        chord_tolerance: deflection,
        rim_growth: 0.,
        tip_spacing: 0.,
        tip_growth: 0.,
        budget: 0,
        axial_layers: 0,
        order: 1,
    };
    call(path, "surface", &controls, None)
}

fn call(
    path: &Path,
    method: &str,
    controls: &Controls,
    brep: Option<&Path>,
) -> Result<Import, String> {
    let ext = path
        .extension()
        .and_then(|v| v.to_str())
        .unwrap_or_default();
    let iges = match ext.to_ascii_lowercase().as_str() {
        "step" | "stp" => false,
        "iges" | "igs" => true,
        _ => return Err("expected a STEP or IGES file".into()),
    };
    let path = c_path(path)?;
    let method = CString::new(method).expect("static method name");
    let brep = brep.map(c_path).transpose()?;
    let mut buffer = std::ptr::null_mut();
    #[cfg(feature = "wheel-bridge")]
    let (meshers_cad_read, meshers_cad_free) = wheel::functions()?;
    // SAFETY: All pointers refer to live local storage for this call. The native
    // side catches exceptions and sets buffer to an owned C string or null (OOM).
    let status = unsafe {
        meshers_cad_read(
            path.as_ptr(),
            i32::from(iges),
            method.as_ptr(),
            controls,
            brep.as_ref().map_or(std::ptr::null(), |p| p.as_ptr()),
            &mut buffer,
        )
    };
    if buffer.is_null() {
        return Err("Native CAD import ran out of memory".into());
    }
    // SAFETY: The native allocation and its matching destructor belong to the same library.
    let bytes = unsafe { CStr::from_ptr(buffer) }.to_bytes();
    let parsed = if status == 0 {
        serde_json::from_slice(bytes).map_err(|e| format!("Invalid native CAD response: {e}"))
    } else {
        Err(String::from_utf8_lossy(bytes).into_owned())
    };
    unsafe { meshers_cad_free(buffer) };
    parsed
}
