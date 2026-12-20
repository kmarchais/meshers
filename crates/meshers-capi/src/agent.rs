//! An opaque session owns the mesh and the most recent response.
use crate::{
    error::{Failure, guard, meshers_status},
    ffi,
};
use meshers_core::agent::Session;
use std::ffi::{CStr, CString, c_char};

pub struct meshers_session(Session, CString);

unsafe fn text<'a>(p: *const c_char) -> Result<&'a str, Failure> {
    if p.is_null() {
        return Err(Failure::invalid("null JSON"));
    }
    // SAFETY: the caller supplies a readable NUL-terminated string.
    unsafe { CStr::from_ptr(p) }
        .to_str()
        .map_err(|_| Failure::invalid("invalid UTF-8"))
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_session_open(
    bundle: *const c_char,
    out: *mut *mut meshers_session,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller supplies a writable slot and a NUL-terminated input.
        let (slot, input) = unsafe { (ffi::out_slot(out)?, text(bundle)?) };
        let session = Session::from_json(input).map_err(Failure::invalid)?;
        ffi::give(slot, meshers_session(session, CString::default()));
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_session_call(
    session: *mut meshers_session,
    revision: u64,
    request: *const c_char,
    out: *mut *const c_char,
) -> meshers_status {
    guard(|| {
        // SAFETY: exclusive live session, writable output slot and readable JSON.
        let (slot, s, input) = unsafe {
            (
                ffi::out_slot(out.cast::<*mut c_char>())?,
                ffi::handle_mut(session, "session")?,
                text(request)?,
            )
        };
        let response = s.0.call(revision, input).map_err(Failure::invalid)?;
        s.1 = CString::new(response).map_err(|_| Failure::invalid("invalid JSON response"))?;
        *slot = s.1.as_ptr().cast_mut();
        Ok(())
    })
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_session_free(session: *mut meshers_session) {
    // SAFETY: null or a unique handle returned by meshers_session_open.
    unsafe { ffi::release(session) }
}

#[test]
fn agent_rejects_stale_requests_and_clears_the_response() {
    use std::ptr::{null, null_mut};
    let data=cr#"{"version":1,"revision":3,"length_unit":"mm","points":[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],"cells":[[0,1,2,3]]}"#;
    let inspect = cr#"{"op":"inspect"}"#;
    let mut session = null_mut();
    let mut out = null();
    // SAFETY: all inputs are static C strings and the exclusive handle is freed once.
    unsafe {
        assert_eq!(
            meshers_session_open(data.as_ptr(), &mut session),
            crate::MESHERS_OK
        );
        assert_eq!(
            meshers_session_call(session, 3, inspect.as_ptr(), &mut out),
            crate::MESHERS_OK
        );
        assert!(
            CStr::from_ptr(out)
                .to_str()
                .unwrap()
                .contains("\"cells\":1")
        );
        assert_eq!(
            meshers_session_call(session, 2, inspect.as_ptr(), &mut out),
            crate::MESHERS_INVALID_ARGUMENT
        );
        assert!(out.is_null());
        meshers_session_free(session);
    }
}
