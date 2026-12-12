//! Monitoring and cancellation of one meshing call.
//!
//! The meshing code has no failure channel in field evaluation: it asks the field
//! for values and, now and then, calls `ScalarField::check`. A call therefore
//! wraps its fields in [`Run`], which shares a [`CallState`]. When a field
//! callback or the monitor asks to stop, the state remembers it, later
//! evaluations return NaN without calling back, and `check` reports the stop.
use crate::error::{Failure, MESHERS_CANCELLED, Outcome};
use crate::field::{FieldImpl, Stop};
use meshers_core::implicit::ScalarField;
use meshers_core::{MeshingError, Point};
use std::ffi::{CStr, c_char, c_int, c_void};
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Mutex, PoisonError};
use std::time::{Duration, Instant};

/// `meshers_monitor_fn`: non-zero cancels the call.
pub type meshers_monitor_fn =
    unsafe extern "C" fn(user: *mut c_void, stage: *const c_char, fraction: f64) -> c_int;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct meshers_monitor {
    pub poll: Option<meshers_monitor_fn>,
    pub user: *mut c_void,
}

impl meshers_monitor {
    pub(crate) const NONE: Self = Self {
        poll: None,
        user: std::ptr::null_mut(),
    };
}

/// Shortest time between two calls of the monitor.
const POLL_INTERVAL: Duration = Duration::from_millis(50);

/// Stage labels given to the monitor.
pub(crate) const STAGES: [&CStr; 4] = [c"volume", c"extract", c"remesh", c"check"];
pub(crate) const VOLUME: usize = 0;
#[cfg(feature = "surface")]
pub(crate) const EXTRACT: usize = 1;
#[cfg(feature = "surface")]
pub(crate) const REMESH: usize = 2;
#[cfg(feature = "surface")]
pub(crate) const CHECK: usize = 3;

pub(crate) struct CallState {
    monitor: meshers_monitor,
    stage: AtomicUsize,
    stopped: AtomicBool,
    reason: Mutex<Option<String>>,
    /// Time of the last monitor call. Holding the lock serialises the calls.
    polled: Mutex<Option<Instant>>,
}

// SAFETY: the raw user pointer is only handed back to the monitor callback. The
// header states that the monitor may be called from worker threads, one call at
// a time, and `polled` is held around every call.
unsafe impl Send for CallState {}
// SAFETY: as above; the other fields are atomics and mutexes.
unsafe impl Sync for CallState {}

impl CallState {
    pub fn new(monitor: meshers_monitor, stage: usize) -> Self {
        Self {
            monitor,
            stage: AtomicUsize::new(stage),
            stopped: AtomicBool::new(false),
            reason: Mutex::new(None),
            polled: Mutex::new(None),
        }
    }

    #[cfg(feature = "surface")]
    pub fn stage(&self, stage: usize) {
        self.stage.store(stage, Ordering::Relaxed);
    }

    fn stopped(&self) -> bool {
        self.stopped.load(Ordering::Relaxed)
    }

    fn stop(&self, reason: String) {
        let mut slot = self.reason.lock().unwrap_or_else(PoisonError::into_inner);
        // The first request is the one reported.
        if slot.is_none() {
            *slot = Some(reason);
        }
        self.stopped.store(true, Ordering::Relaxed);
    }

    /// Record that a field callback asked to stop.
    pub fn stop_callback(&self, stop: &Stop) {
        self.stop(stop.message());
    }

    /// Call the monitor, unless it was called a moment ago or is being called by
    /// another thread.
    fn poll(&self) -> Result<(), String> {
        const CANCELLED: &str = "the call was cancelled";
        if self.stopped() {
            return Err(CANCELLED.into());
        }
        let Some(poll) = self.monitor.poll else {
            return Ok(());
        };
        let Ok(mut polled) = self.polled.try_lock() else {
            return Ok(());
        };
        let now = Instant::now();
        if polled.is_some_and(|last| now.duration_since(last) < POLL_INTERVAL) {
            return Ok(());
        }
        *polled = Some(now);
        let stage = STAGES[self.stage.load(Ordering::Relaxed).min(STAGES.len() - 1)];
        // SAFETY: the caller of the meshing function guarantees that the monitor
        // and its user pointer are valid for the call. The label is a static
        // NUL-terminated string and the lock on `polled` serialises the calls.
        let cancel = unsafe { poll(self.monitor.user, stage.as_ptr(), -1.) };
        drop(polled);
        if cancel == 0 {
            return Ok(());
        }
        self.stop("the monitor cancelled the call".into());
        Err(CANCELLED.into())
    }

    /// Run the meshing code. A stop request wins over whatever the meshing code
    /// made of the NaN values it was fed, including a panic.
    pub fn run<T>(&self, body: impl FnOnce() -> Result<T, MeshingError>) -> Outcome<T> {
        let result = catch_unwind(AssertUnwindSafe(body));
        if self.stopped() {
            let reason = self
                .reason
                .lock()
                .unwrap_or_else(PoisonError::into_inner)
                .clone()
                .unwrap_or_default();
            if let Err(payload) = result {
                // See `error::guard`: a payload is not dropped at the boundary.
                std::mem::forget(payload);
            }
            return Err(Failure::new(MESHERS_CANCELLED, reason));
        }
        match result {
            Ok(result) => result.map_err(Failure::from),
            Err(payload) => resume_unwind(payload),
        }
    }
}

/// A field as one meshing call sees it.
pub(crate) struct Run<'a> {
    pub field: &'a FieldImpl,
    pub state: &'a CallState,
    /// Whether `check` calls the monitor. One field of a call does, so the
    /// monitor is not called once per field.
    pub polls: bool,
}

impl ScalarField for Run<'_> {
    fn value(&self, point: Point) -> f64 {
        if self.state.stopped() {
            return f64::NAN;
        }
        self.field.value(point).unwrap_or_else(|stop| {
            self.state.stop_callback(&stop);
            f64::NAN
        })
    }
    fn prefers_batches(&self) -> bool {
        self.field.batched()
    }
    fn gradients(&self, points: &[Point]) -> Vec<Option<Point>> {
        self.values_and_gradients(points).1
    }
    fn values(&self, points: &[Point]) -> Vec<f64> {
        if self.state.stopped() {
            return vec![f64::NAN; points.len()];
        }
        self.field.values(points).unwrap_or_else(|stop| {
            self.state.stop_callback(&stop);
            vec![f64::NAN; points.len()]
        })
    }
    fn check(&self) -> Result<(), String> {
        if self.polls {
            self.state.poll()
        } else if self.state.stopped() {
            Err("the call was cancelled".into())
        } else {
            Ok(())
        }
    }
    fn gradient(&self, point: Point) -> Option<Point> {
        self.value_and_gradient(point).1
    }
    fn value_and_gradient(&self, point: Point) -> (f64, Option<Point>) {
        // Without an analytic gradient the meshing code differentiates the values.
        let stopped = (f64::NAN, self.field.has_gradient().then_some([f64::NAN; 3]));
        if self.state.stopped() {
            return stopped;
        }
        self.field.value_and_gradient(point).unwrap_or_else(|stop| {
            self.state.stop_callback(&stop);
            stopped
        })
    }
    fn values_and_gradients(&self, points: &[Point]) -> (Vec<f64>, Vec<Option<Point>>) {
        let stopped = || {
            (
                vec![f64::NAN; points.len()],
                vec![self.field.has_gradient().then_some([f64::NAN; 3]); points.len()],
            )
        };
        if self.state.stopped() {
            return stopped();
        }
        self.field
            .values_and_gradients(points)
            .unwrap_or_else(|stop| {
                self.state.stop_callback(&stop);
                stopped()
            })
    }
}
