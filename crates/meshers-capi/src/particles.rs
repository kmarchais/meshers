//! Particle packings: spheres and rigid instances of sampled level sets.
use crate::error::{Failure, guard, meshers_status};
use crate::ffi::{self, Versioned};
use crate::field::{FieldImpl, meshers_field};
use meshers_core::Point;
use meshers_core::fields::{GridOrder, GridSamples, ParticleSetBuilder, SampledGrid};
use std::ffi::c_void;
use std::sync::Arc;

/// `meshers_scalar_type`.
pub const MESHERS_F32: u32 = 0;
pub const MESHERS_F64: u32 = 1;
/// `meshers_grid_order`.
pub const MESHERS_GRID_K_FASTEST: u32 = 0;
pub const MESHERS_GRID_I_FASTEST: u32 = 1;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct meshers_grid {
    pub struct_size: u32,
    pub values: *const c_void,
    pub value_type: u32,
    pub order: u32,
    pub dims: [usize; 3],
    pub origin: [f64; 3],
    pub spacing: [f64; 3],
}

// SAFETY: `repr(C)`, starts with `struct_size`, and holds a raw pointer, integers
// and floats.
unsafe impl Versioned for meshers_grid {}

impl meshers_grid {
    fn defaults() -> Self {
        Self {
            struct_size: Self::size(),
            values: std::ptr::null(),
            value_type: MESHERS_F64,
            order: MESHERS_GRID_K_FASTEST,
            dims: [0; 3],
            origin: [0.; 3],
            spacing: [0.; 3],
        }
    }
}

/// `meshers_particles`: a set of particles under construction.
pub struct meshers_particles {
    builder: ParticleSetBuilder,
}

/// Set the defaults of a grid description: double samples, k fastest.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_grid_init(grid: *mut meshers_grid) {
    // SAFETY: the caller passes NULL or the address of a `meshers_grid`.
    unsafe { ffi::init(grid, meshers_grid::defaults()) };
}

/// An empty particle set.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_particles_create(
    out: *mut *mut meshers_particles,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes the address of a pointer it owns.
        let out = unsafe { ffi::out_slot(out) }?;
        ffi::give(
            out,
            meshers_particles {
                builder: ParticleSetBuilder::default(),
            },
        );
        Ok(())
    })
}

/// Add spheres.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_particles_add_spheres(
    particles: *mut meshers_particles,
    centers: *const f64,
    radii: *const f64,
    ids: *const u32,
    count: usize,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live handle no other thread is using.
        let particles = unsafe { ffi::handle_mut(particles, "particles") }?;
        // SAFETY: the caller provides `3 * count` coordinates.
        let centers = unsafe { ffi::groups::<f64, 3>(centers, count, "centers") }?;
        // SAFETY: the caller provides `count` radii.
        let radii = unsafe { ffi::slice(radii, count, "radii") }?;
        // SAFETY: the caller provides NULL or `count` ids.
        let ids = unsafe { ffi::optional(ids, count, "ids") }?;
        particles.builder.add_spheres(centers, radii, ids)?;
        Ok(())
    })
}

/// Register a shape given as a sampled level set.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_particles_add_shape(
    particles: *mut meshers_particles,
    grid: *const meshers_grid,
    shape_index: *mut u32,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live handle no other thread is using.
        let particles = unsafe { ffi::handle_mut(particles, "particles") }?;
        // SAFETY: the caller passes a struct that holds `struct_size` bytes.
        let grid = unsafe { ffi::read_options(grid, meshers_grid::defaults(), "the grid") }?;
        if shape_index.is_null() || !shape_index.is_aligned() {
            return Err(Failure::invalid("shape_index is NULL or misaligned"));
        }
        let index = u32::try_from(particles.builder.shape_count())
            .map_err(|_| Failure::invalid("too many shapes"))?;
        let count = grid
            .dims
            .iter()
            .try_fold(1usize, |count, &n| count.checked_mul(n))
            .ok_or_else(|| Failure::invalid("the grid dimensions overflow"))?;
        if grid.values.is_null() {
            return Err(Failure::invalid("the grid values are NULL"));
        }
        let samples = if grid.value_type == MESHERS_F32 {
            // SAFETY: the caller provides `nx * ny * nz` float samples.
            let values =
                unsafe { ffi::slice(grid.values.cast::<f32>(), count, "the grid values") }?;
            GridSamples::F32(values.to_vec())
        } else if grid.value_type == MESHERS_F64 {
            // SAFETY: the caller provides `nx * ny * nz` double samples.
            let values =
                unsafe { ffi::slice(grid.values.cast::<f64>(), count, "the grid values") }?;
            GridSamples::F64(values.to_vec())
        } else {
            return Err(Failure::invalid(format!(
                "{} is not a meshers_scalar_type",
                grid.value_type
            )));
        };
        let order = match grid.order {
            MESHERS_GRID_K_FASTEST => GridOrder::KFastest,
            MESHERS_GRID_I_FASTEST => GridOrder::IFastest,
            other => {
                return Err(Failure::invalid(format!(
                    "{other} is not a meshers_grid_order"
                )));
            }
        };
        let shape = SampledGrid::new(samples, order, grid.dims, grid.origin, grid.spacing)?;
        particles.builder.add_shape(shape);
        // SAFETY: checked non-null and aligned above; the caller guarantees it
        // addresses an integer it owns.
        unsafe { shape_index.write(index) };
        Ok(())
    })
}

/// Add rigid instances of a registered shape.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_particles_add_instances(
    particles: *mut meshers_particles,
    shape_index: u32,
    rotations: *const f64,
    translations: *const f64,
    ids: *const u32,
    count: usize,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live handle no other thread is using.
        let particles = unsafe { ffi::handle_mut(particles, "particles") }?;
        // SAFETY: the caller provides `9 * count` numbers; a row-major matrix is
        // three rows of three numbers without padding.
        let rotations = unsafe {
            ffi::groups::<[f64; 3], 3>(rotations.cast::<[f64; 3]>(), count, "rotations")
        }?;
        // SAFETY: the caller provides `3 * count` coordinates.
        let translations = unsafe { ffi::groups::<f64, 3>(translations, count, "translations") }?;
        // SAFETY: the caller provides NULL or `count` ids.
        let ids = unsafe { ffi::optional(ids, count, "ids") }?;
        particles
            .builder
            .add_instances(shape_index as usize, rotations, translations, ids)?;
        Ok(())
    })
}

/// Declare the periodic axes of the box that holds the particles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_particles_set_periodic(
    particles: *mut meshers_particles,
    bounds_min: *const f64,
    bounds_max: *const f64,
    periodic: *const u8,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live handle no other thread is using.
        let particles = unsafe { ffi::handle_mut(particles, "particles") }?;
        // SAFETY: the caller provides three coordinates.
        let lower: Point = unsafe { ffi::groups::<f64, 3>(bounds_min, 1, "bounds_min") }?[0];
        // SAFETY: the caller provides three coordinates.
        let upper: Point = unsafe { ffi::groups::<f64, 3>(bounds_max, 1, "bounds_max") }?[0];
        // SAFETY: the caller provides three flags.
        let flags = unsafe { ffi::groups::<u8, 3>(periodic, 1, "periodic") }?[0];
        particles
            .builder
            .set_periodic([lower, upper], flags.map(|flag| flag != 0))?;
        Ok(())
    })
}

/// The field of the particles added so far.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_particles_field(
    particles: *const meshers_particles,
    out: *mut *mut meshers_field,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes the address of a pointer it owns.
        let out = unsafe { ffi::out_slot(out) }?;
        // SAFETY: the caller passes a live handle.
        let particles = unsafe { ffi::handle(particles, "particles") }?;
        let set = particles.builder.build()?;
        ffi::give(
            out,
            meshers_field {
                inner: Arc::new(FieldImpl::Particles(set)),
            },
        );
        Ok(())
    })
}

/// Release a particle set. NULL is ignored.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_particles_free(particles: *mut meshers_particles) {
    crate::error::shield((), || {
        // SAFETY: the caller passes NULL or a set it has not freed yet.
        unsafe { ffi::release(particles) };
    });
}
