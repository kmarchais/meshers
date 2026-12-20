use meshers_core::{
    Point,
    delaunay::{CavityEngine, ResidentEngine, ResidentRun},
};
use std::ffi::{CStr, c_char, c_void};

/// NVTX ranges are thread-local. Keep the guard inside this call.
pub fn range<T>(name: &CStr, f: impl FnOnce() -> T) -> T {
    struct End;
    impl Drop for End {
        fn drop(&mut self) {
            // SAFETY: matches the push below on the same thread.
            unsafe { end_range() };
        }
    }
    // SAFETY: NVTX reads the nul-terminated message during the call.
    unsafe { begin_range(name.as_ptr()) };
    let _end = End;
    f()
}

#[repr(C)]
#[derive(Default)]
struct CResidentStats {
    num_cells: u32,
    deferred_count: u32,
    waves: u32,
    committed: u32,
    conflicts: u32,
    total_dead: u32,
    rejected: [u32; 5],
    kernel_ms: f32,
    transfer_ms: f32,
    allocated_bytes: u64,
    small_waves: u32,
    peak_wave: u32,
    sm_count: u32,
}

unsafe extern "C" {
    fn begin_range(name: *const c_char);
    fn end_range();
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
    fn create_resident(
        dst: *mut *mut c_void,
        xyz: *const Point,
        count: u32,
        hints: *const u32,
        capacity: u32,
        max_wave: u32,
    ) -> i32;
    fn release_resident(device: *mut c_void);
    fn enable_device_schedule(device: *mut c_void) -> i32;
    fn run_resident_waves(
        device: *mut c_void,
        init_cells: *const [u32; 8],
        init_count: u32,
        rest_sites: *const u32,
        rest_count: u32,
        out_cells: *mut [u32; 8],
        out_cells_cap: u32,
        out_deferred: *mut u32,
        out_deferred_cap: u32,
        retry_percent: u32,
        stats_out: *mut CResidentStats,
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

#[derive(Default)]
pub struct Schedule {
    pub bootstrap: Option<usize>,
    pub retry_percent: u32,
    pub device: bool,
}

pub struct ResidentGpu {
    raw: *mut c_void,
    schedule: Schedule,
    pub small_waves: u32,
    pub peak_wave: u32,
    pub sm_count: u32,
    pub kernel_ms: f64,
    pub transfer_ms: f64,
    pub rejected: [usize; 5],
    pub allocated_bytes: u64,
}

impl Drop for ResidentGpu {
    fn drop(&mut self) {
        // SAFETY: sole owner, also valid after partial initialization.
        unsafe { release_resident(self.raw) }
    }
}

impl ResidentGpu {
    pub fn new(
        p: &[Point],
        hints: &[usize],
        max_wave: usize,
        capacity: usize,
        schedule: Schedule,
    ) -> Result<Self, String> {
        let h: Vec<u32> = if hints.len() == p.len() {
            hints
                .iter()
                .map(|&v| u32::try_from(v).unwrap_or(u32::MAX))
                .collect()
        } else {
            vec![u32::MAX; p.len()]
        };
        let mut d = Self {
            raw: std::ptr::null_mut(),
            schedule,
            small_waves: 0,
            peak_wave: 0,
            sm_count: 0,
            kernel_ms: 0.,
            transfer_ms: 0.,
            rejected: [0; 5],
            allocated_bytes: 0,
        };
        // SAFETY: p and h are contiguous and synchronously copied on the device.
        let code = unsafe {
            create_resident(
                &mut d.raw,
                p.as_ptr(),
                p.len().try_into().unwrap(),
                h.as_ptr(),
                capacity.try_into().unwrap(),
                max_wave.try_into().unwrap(),
            )
        };
        if code != 0 {
            return Err(format!("CUDA resident initialization failed: {code}"));
        }
        if d.schedule.device {
            // SAFETY: the initialized resident allocation remains owned by d.
            let code = unsafe { enable_device_schedule(d.raw) };
            if code != 0 {
                return Err(format!("CUDA device scheduler unavailable: {code}"));
            }
        }
        Ok(d)
    }
}

impl ResidentEngine for ResidentGpu {
    fn bootstrap_sites(&self) -> Option<usize> {
        self.schedule.bootstrap
    }

    fn run_waves(
        &mut self,
        init_cells: &[[u32; 8]],
        rest_sites: &[u32],
        out_cells: &mut [[u32; 8]],
        out_deferred: &mut [u32],
    ) -> Result<ResidentRun, String> {
        let mut cstats = CResidentStats::default();
        // SAFETY: layouts match C++ static layout; all slices remain live until return.
        let code = range(c"Resident waves", || unsafe {
            run_resident_waves(
                self.raw,
                init_cells.as_ptr(),
                init_cells.len().try_into().unwrap(),
                rest_sites.as_ptr(),
                rest_sites.len().try_into().unwrap(),
                out_cells.as_mut_ptr(),
                out_cells.len().try_into().unwrap(),
                out_deferred.as_mut_ptr(),
                out_deferred.len().try_into().unwrap(),
                self.schedule.retry_percent,
                &mut cstats,
            )
        });
        if code != 0 {
            return Err(format!("CUDA resident waves failed: {code}"));
        }
        self.kernel_ms = f64::from(cstats.kernel_ms);
        self.transfer_ms = f64::from(cstats.transfer_ms);
        self.rejected = cstats.rejected.map(|v| v as usize);
        self.allocated_bytes = cstats.allocated_bytes;
        self.small_waves = cstats.small_waves;
        self.peak_wave = cstats.peak_wave;
        self.sm_count = cstats.sm_count;
        Ok(ResidentRun {
            num_cells: cstats.num_cells as usize,
            deferred: cstats.deferred_count as usize,
            waves: cstats.waves as usize,
            committed: cstats.committed as usize,
            conflicts: cstats.conflicts as usize,
            dead: cstats.total_dead as usize,
        })
    }
}
