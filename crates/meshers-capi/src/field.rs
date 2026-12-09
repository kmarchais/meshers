//! Scalar fields: caller callbacks, particle sets, triangle surfaces and the
//! complement of another field.
use crate::error::{Failure, MESHERS_CANCELLED, Outcome, guard, meshers_status};
use crate::ffi::{self, Versioned};
use meshers_core::fields::{NO_PARTICLE, ParticleSet, TriangleDistance};
use meshers_core::implicit::ScalarField;
use meshers_core::{Point, cross, dot, sub};
use std::ffi::{c_int, c_void};
use std::sync::{Arc, Mutex, PoisonError};

/// `MESHERS_NO_ID`.
pub const MESHERS_NO_ID: u32 = NO_PARTICLE;

/// `meshers_field_fn`: batched evaluation, non-zero aborts the call.
pub type meshers_field_fn = unsafe extern "C" fn(
    user: *mut c_void,
    count: usize,
    points: *const f64,
    values: *mut f64,
    gradients: *mut f64,
) -> c_int;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct meshers_callback_field {
    pub struct_size: u32,
    pub evaluate: Option<meshers_field_fn>,
    pub user: *mut c_void,
    pub has_gradient: u8,
    pub thread_safe: u8,
}

// SAFETY: `repr(C)`, starts with `struct_size`, and holds an optional function
// pointer, a raw pointer and integers.
unsafe impl Versioned for meshers_callback_field {}

impl meshers_callback_field {
    fn defaults() -> Self {
        Self {
            struct_size: Self::size(),
            evaluate: None,
            user: std::ptr::null_mut(),
            has_gradient: 0,
            thread_safe: 0,
        }
    }
}

/// `meshers_field`: an immutable field, shared with the fields derived from it.
pub struct meshers_field {
    pub(crate) inner: Arc<FieldImpl>,
}

/// A field callback asked to stop, with the code it returned.
pub(crate) struct Stop(pub c_int);

impl Stop {
    pub fn message(&self) -> String {
        format!("the field callback returned {}", self.0)
    }
}

impl From<Stop> for Failure {
    fn from(stop: Stop) -> Self {
        Self::new(MESHERS_CANCELLED, stop.message())
    }
}

pub(crate) struct CallbackField {
    evaluate: meshers_field_fn,
    user: *mut c_void,
    has_gradient: bool,
    /// Held around every call when the callback is not thread safe.
    serial: Option<Mutex<()>>,
}

// SAFETY: the user pointer is only handed back to the callback. The header
// requires the callback and the pointer to stay valid until the field is freed,
// and says that calls may come from worker threads: one at a time (`serial`)
// unless the caller declared the callback thread safe.
unsafe impl Send for CallbackField {}
// SAFETY: as above.
unsafe impl Sync for CallbackField {}

impl CallbackField {
    /// Values and, when asked, gradients. Entries the callback leaves untouched
    /// are NaN, which the meshing code refuses.
    fn call(
        &self,
        points: &[Point],
        gradients: bool,
    ) -> Result<(Vec<f64>, Option<Vec<Point>>), Stop> {
        let mut values = vec![f64::NAN; points.len()];
        let mut slopes = gradients.then(|| vec![[f64::NAN; 3]; points.len()]);
        if points.is_empty() {
            return Ok((values, slopes));
        }
        let slopes_pointer = slopes.as_mut().map_or(std::ptr::null_mut(), |slopes| {
            slopes.as_mut_ptr().cast::<f64>()
        });
        let serial = self
            .serial
            .as_ref()
            .map(|lock| lock.lock().unwrap_or_else(PoisonError::into_inner));
        // SAFETY: the callback is valid by the contract of
        // `meshers_field_from_callback`. `points` holds `3 * count` readable
        // numbers, `values` `count` writable ones and `slopes`, when present,
        // `3 * count`: `[f64; 3]` is three numbers without padding.
        let stop = unsafe {
            (self.evaluate)(
                self.user,
                points.len(),
                points.as_ptr().cast::<f64>(),
                values.as_mut_ptr(),
                slopes_pointer,
            )
        };
        drop(serial);
        if stop == 0 {
            Ok((values, slopes))
        } else {
            Err(Stop(stop))
        }
    }
}

pub(crate) enum FieldImpl {
    Callback(CallbackField),
    Particles(ParticleSet),
    // Built by meshers_remesh_surface only.
    #[cfg_attr(not(feature = "surface"), allow(dead_code))]
    Triangles(TriangleDistance),
    Complement(Arc<FieldImpl>),
}

impl FieldImpl {
    /// Whether one call for many points is cheaper than many calls.
    pub fn batched(&self) -> bool {
        match self {
            Self::Callback(_) => true,
            Self::Particles(_) | Self::Triangles(_) => false,
            Self::Complement(field) => field.batched(),
        }
    }

    pub fn has_gradient(&self) -> bool {
        match self {
            Self::Callback(callback) => callback.has_gradient,
            Self::Particles(_) | Self::Triangles(_) => true,
            Self::Complement(field) => field.has_gradient(),
        }
    }

    pub fn value(&self, point: Point) -> Result<f64, Stop> {
        Ok(match self {
            Self::Callback(callback) => callback.call(&[point], false)?.0[0],
            Self::Particles(set) => set.value(point),
            Self::Triangles(surface) => surface.value(point),
            Self::Complement(field) => -field.value(point)?,
        })
    }

    pub fn values(&self, points: &[Point]) -> Result<Vec<f64>, Stop> {
        Ok(match self {
            Self::Callback(callback) => callback.call(points, false)?.0,
            Self::Particles(set) => set.values(points),
            Self::Triangles(surface) => surface.values(points),
            Self::Complement(field) => {
                let mut values = field.values(points)?;
                for value in &mut values {
                    *value = -*value;
                }
                values
            }
        })
    }

    /// The value and the analytic gradient, `None` for a field without one.
    pub fn value_and_gradient(&self, point: Point) -> Result<(f64, Option<Point>), Stop> {
        Ok(match self {
            Self::Callback(callback) => {
                let (values, slopes) = callback.call(&[point], callback.has_gradient)?;
                (values[0], slopes.map(|slopes| slopes[0]))
            }
            Self::Particles(set) => set.value_and_gradient(point),
            Self::Triangles(surface) => surface.value_and_gradient(point),
            Self::Complement(field) => {
                let (value, slope) = field.value_and_gradient(point)?;
                (-value, slope.map(|slope| slope.map(|component| -component)))
            }
        })
    }

    pub fn values_and_gradients(
        &self,
        points: &[Point],
    ) -> Result<(Vec<f64>, Vec<Option<Point>>), Stop> {
        Ok(match self {
            Self::Callback(callback) => {
                let (values, slopes) = callback.call(points, callback.has_gradient)?;
                let slopes = match slopes {
                    Some(slopes) => slopes.into_iter().map(Some).collect(),
                    None => vec![None; points.len()],
                };
                (values, slopes)
            }
            Self::Particles(set) => set.values_and_gradients(points),
            Self::Triangles(surface) => surface.values_and_gradients(points),
            Self::Complement(field) => {
                let (mut values, mut slopes) = field.values_and_gradients(points)?;
                for value in &mut values {
                    *value = -*value;
                }
                for slope in slopes.iter_mut().flatten() {
                    *slope = slope.map(|component| -component);
                }
                (values, slopes)
            }
        })
    }
}

/// Set the defaults of a callback field description.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_callback_field_init(options: *mut meshers_callback_field) {
    // SAFETY: the caller passes NULL or the address of a `meshers_callback_field`.
    unsafe { ffi::init(options, meshers_callback_field::defaults()) };
}

/// A field evaluated by a caller function.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_field_from_callback(
    options: *const meshers_callback_field,
    out: *mut *mut meshers_field,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes the address of a pointer it owns.
        let out = unsafe { ffi::out_slot(out) }?;
        // SAFETY: the caller passes a struct that holds `struct_size` bytes.
        let options = unsafe {
            ffi::read_options(
                options,
                meshers_callback_field::defaults(),
                "the callback field",
            )
        }?;
        let Some(evaluate) = options.evaluate else {
            return Err(Failure::invalid("the evaluate callback is NULL"));
        };
        let field = FieldImpl::Callback(CallbackField {
            evaluate,
            user: options.user,
            has_gradient: options.has_gradient != 0,
            serial: (options.thread_safe == 0).then(|| Mutex::new(())),
        });
        ffi::give(
            out,
            meshers_field {
                inner: Arc::new(field),
            },
        );
        Ok(())
    })
}

// Called by meshers_remesh_surface only.
#[cfg_attr(not(feature = "surface"), allow(dead_code))]
pub(crate) fn triangle_distance(
    points: &[Point],
    triangles: &[[u32; 3]],
) -> Outcome<TriangleDistance> {
    let triangles: Vec<[usize; 3]> = triangles
        .iter()
        .map(|triangle| triangle.map(|node| node as usize))
        .collect();
    let distance = TriangleDistance::new(points.to_vec(), &triangles).map_err(Failure::from)?;
    // A closed surface that faces inward bounds the complement of the solid: its
    // signed distance would give the box with a cavity. `new` has checked the
    // indices and that at least one triangle has area.
    let origin = points[triangles[0][0]];
    let volume = triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.map(|node| sub(points[node], origin));
            dot(a, cross(b, c))
        })
        .sum::<f64>()
        / 6.;
    if volume.is_nan() || volume <= 0. {
        return Err(Failure::invalid(format!(
            "the surface encloses a signed volume of {volume}: it must be closed and \
             face outward, its triangles counter-clockwise seen from outside"
        )));
    }
    Ok(distance)
}

/// Release a field. NULL is ignored.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_field_free(field: *mut meshers_field) {
    crate::error::shield((), || {
        // SAFETY: the caller passes NULL or a field it has not freed yet.
        unsafe { ffi::release(field) };
    });
}
