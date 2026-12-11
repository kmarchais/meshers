//! Opt-in CUDA field batches for Meshers. The CPU still generates and checks every cell.
use meshers_core::{Point, implicit::ScalarField};
use std::{ffi::c_void, ptr::NonNull, sync::Mutex};

/// One term is [kx, ky, kz, phase, amplitude] in radians and field units.
pub type Mode = [f64; 5];
const CAPACITY: usize = 65536;
unsafe extern "C" {
    fn meshers_fourier_create(
        modes: *const Mode,
        count: i32,
        capacity: i32,
        out: *mut *mut c_void,
    ) -> i32;
    fn meshers_fourier_sample(
        device: *mut c_void,
        points: *const Point,
        n: i32,
        out: *mut f64,
    ) -> i32;
    fn meshers_fourier_drop(device: *mut c_void);
}
struct Device(NonNull<c_void>);
// SAFETY: Buffers are unique, mutex-guarded and select their CUDA device on every call.
unsafe impl Send for Device {}
impl Drop for Device {
    fn drop(&mut self) {
        // SAFETY: sole owner, all sample calls are synchronous.
        unsafe { meshers_fourier_drop(self.0.as_ptr()) }
    }
}

/// CPU reference and scalar evaluator for the same Fourier sum.
#[derive(Clone)]
pub struct Fourier(Vec<Mode>);
impl Fourier {
    /// Rejects empty or nonfinite coefficient tables.
    pub fn new(modes: Vec<Mode>) -> Result<Self, String> {
        if modes.is_empty()
            || modes.len() > i32::MAX as usize / 5
            || !modes.iter().flatten().all(|v| v.is_finite())
        {
            return Err("invalid Fourier mode table".into());
        }
        Ok(Self(modes))
    }
}
impl ScalarField for Fourier {
    fn value(&self, [x, y, z]: Point) -> f64 {
        self.0
            .iter()
            .map(|&[a, b, c, p, w]| w * (a * x + b * y + c * z + p).sin())
            .sum()
    }
    fn gradient(&self, [x, y, z]: Point) -> Option<Point> {
        let mut g = [0.; 3];
        for &[a, b, c, p, w] in &self.0 {
            let d = w * (a * x + b * y + c * z + p).cos();
            for (v, k) in g.iter_mut().zip([a, b, c]) {
                *v += k * d;
            }
        }
        Some(g)
    }
}

/// Persistent CUDA buffers. Small calls, gradients and individual probes use
/// the matching scalar implementation. Device errors abort meshing.
pub struct CudaFourier {
    field: Fourier,
    device: Mutex<Device>,
    error: std::sync::OnceLock<String>,
}
impl CudaFourier {
    pub fn new(field: Fourier) -> Result<Self, String> {
        let mut ptr = std::ptr::null_mut();
        // SAFETY: coefficients are contiguous rows, copied before returning.
        let status = unsafe {
            meshers_fourier_create(
                field.0.as_ptr(),
                field.0.len() as i32,
                CAPACITY as i32,
                &mut ptr,
            )
        };
        if status != 0 {
            return Err(format!("CUDA initialization failed ({status})"));
        }
        Ok(Self {
            field,
            device: Mutex::new(Device(
                NonNull::new(ptr).ok_or("missing CUDA device buffers")?,
            )),
            error: Default::default(),
        })
    }
    /// Force device evaluation, including transfers. Blocks until all output is ready.
    pub fn sample(&self, points: &[Point]) -> Result<Vec<f64>, String> {
        let mut values = vec![0.; points.len()];
        let device = self
            .device
            .lock()
            .map_err(|_| "CUDA buffer lock poisoned")?;
        for (src, dst) in points.chunks(CAPACITY).zip(values.chunks_mut(CAPACITY)) {
            // SAFETY: contiguous triples and equally many output doubles, within capacity.
            let status = unsafe {
                meshers_fourier_sample(
                    device.0.as_ptr(),
                    src.as_ptr(),
                    src.len() as i32,
                    dst.as_mut_ptr(),
                )
            };
            if status != 0 {
                return Err(format!("CUDA evaluation failed ({status})"));
            }
        }
        Ok(values)
    }
}
impl ScalarField for CudaFourier {
    fn value(&self, p: Point) -> f64 {
        self.field.value(p)
    }
    fn gradient(&self, p: Point) -> Option<Point> {
        self.field.gradient(p)
    }
    fn values(&self, points: &[Point]) -> Vec<f64> {
        if points.len() < 512 {
            return self.field.values(points);
        }
        self.sample(points).unwrap_or_else(|e| {
            let _ = self.error.set(e);
            vec![f64::NAN; points.len()]
        })
    }
    fn check(&self) -> Result<(), String> {
        self.error.get().map_or(Ok(()), |e| Err(e.clone()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rejects_invalid_modes() {
        assert!(Fourier::new(vec![]).is_err());
        assert!(Fourier::new(vec![[f64::NAN; 5]]).is_err());
    }
    #[test]
    fn device_matches_cpu_across_chunk_boundary() {
        let f = Fourier::new(vec![[1., 2., 3., 1., 0.1], [4., -3., 2., 1., -0.7]]).unwrap();
        let gpu = CudaFourier::new(f.clone()).unwrap();
        let p: Vec<_> = (0..CAPACITY + 1)
            .map(|i| [i as f64 / 500., 0.8, -1.23])
            .collect();
        assert_eq!(gpu.sample(&[]).unwrap(), Vec::<f64>::new());
        assert!(
            gpu.sample(&p)
                .unwrap()
                .iter()
                .zip(f.values(&p))
                .all(|(a, b)| (a - b).abs() < 1e-12)
        );
    }
}
