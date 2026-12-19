use meshers_core::{Point, delaunay::CavityEngine};
use std::ffi::c_void;

unsafe extern "C" {
    fn create_device(
        dst: *mut *mut c_void,
        xyz: *const Point,
        count: u32,
        capacity: u32,
        width: u32,
    ) -> i32;
    fn release_device(device: *mut c_void);
    fn search_device(
        device: *mut c_void,
        updates: *const [u32; 9],
        n: u32,
        jobs: *const [u32; 2],
        count: u32,
        output: *mut [u32; 65],
        ms: *mut f32,
    ) -> i32;
}

pub struct Device {
    raw: *mut c_void,
    pub ms: f64,
    pub rejected: [usize; 5],
}

impl Drop for Device {
    fn drop(&mut self) {
        // SAFETY: sole owner, also valid after partial initialization.
        unsafe { release_device(self.raw) }
    }
}

impl Device {
    pub fn new(p: &[Point], width: usize, capacity: usize) -> Result<Self, String> {
        let mut d = Self {
            raw: std::ptr::null_mut(),
            ms: 0.,
            rejected: [0; 5],
        };
        // SAFETY: xyz is contiguous, synchronously copied. The driver validates
        // all dimensions and the device receives no pointers to live Rust cells.
        let code = unsafe {
            create_device(
                &mut d.raw,
                p.as_ptr(),
                p.len().try_into().unwrap(),
                capacity.try_into().unwrap(),
                width.try_into().unwrap(),
            )
        };
        if code != 0 {
            return Err(format!("CUDA initialization failed: {code}"));
        }
        Ok(d)
    }
}
impl CavityEngine for Device {
    fn search(
        &mut self,
        updates: &[[u32; 9]],
        jobs: &[[u32; 2]],
        out: &mut [[u32; 65]],
    ) -> Result<(), String> {
        assert_eq!(jobs.len(), out.len());
        let mut ms = 0.;
        // SAFETY: C++ asserts matching layouts. Both inputs and the exclusive
        // output slice live until the synchronous return.
        let code = unsafe {
            search_device(
                self.raw,
                updates.as_ptr(),
                updates.len().try_into().unwrap(),
                jobs.as_ptr(),
                jobs.len().try_into().unwrap(),
                out.as_mut_ptr(),
                &mut ms,
            )
        };
        if code != 0 {
            return Err(format!("CUDA batch failed: {code}"));
        }
        self.ms += f64::from(ms);
        for row in out {
            if row[0] == 0 {
                self.rejected[row[1] as usize - 1] += 1;
            }
        }
        Ok(())
    }
}
