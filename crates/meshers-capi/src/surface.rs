//! Triangle surfaces: extraction from a field, remeshing towards target lengths.
use crate::error::{guard, meshers_status};
use crate::ffi::{self, Versioned};
use crate::field::meshers_field;
use crate::mesh::meshers_mesh;
use crate::monitor::meshers_monitor;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct meshers_surface_options {
    pub struct_size: u32,
    pub bounds_min: [f64; 3],
    pub bounds_max: [f64; 3],
    pub cells: u32,
    pub remesh: u8,
    pub tolerance: f64,
    pub min_length: f64,
    pub max_length: f64,
    pub gradation: f64,
    pub iterations: u32,
    pub balanced: u8,
    pub fast: u8,
    pub threads: u32,
    pub monitor: meshers_monitor,
    pub feature_angle: f64,
}

// SAFETY: `repr(C)`, starts with `struct_size`, and holds integers, floats and a
// monitor made of an optional function pointer and a raw pointer.
unsafe impl Versioned for meshers_surface_options {}

impl meshers_surface_options {
    /// No box (it must be set, except for `meshers_remesh_surface`), 32 sampling
    /// cells, remeshing in 8 iterations, all processors. A zero tolerance or
    /// length means "derive it from the box".
    pub(crate) fn defaults() -> Self {
        Self {
            struct_size: Self::size(),
            bounds_min: [0.; 3],
            bounds_max: [0.; 3],
            cells: 32,
            remesh: 1,
            tolerance: 0.,
            min_length: 0.,
            max_length: 0.,
            gradation: 0.,
            iterations: 8,
            balanced: 0,
            fast: 0,
            threads: 0,
            monitor: meshers_monitor::NONE,
            feature_angle: 0.,
        }
    }
}

/// 1 when the surface functions are built in.
#[unsafe(no_mangle)]
pub extern "C" fn meshers_has_surface_meshing() -> u8 {
    u8::from(cfg!(feature = "surface"))
}

/// Set the defaults of the surface options.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_surface_options_init(options: *mut meshers_surface_options) {
    // SAFETY: the caller passes NULL or the address of a `meshers_surface_options`.
    unsafe { ffi::init(options, meshers_surface_options::defaults()) };
}

/// Closed triangle surface of the solid of a field, cut by the box.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_generate_surface(
    field: *const meshers_field,
    size: *const meshers_field,
    options: *const meshers_surface_options,
    out: *mut *mut meshers_mesh,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes the address of a pointer it owns.
        let out = unsafe { ffi::out_slot(out) }?;
        // SAFETY: the caller passes a live field handle.
        let field = unsafe { ffi::handle(field, "field") }?;
        // SAFETY: the caller passes NULL or a live field handle.
        let size = unsafe { ffi::optional_handle(size, "size") }?;
        // SAFETY: the caller passes a struct that holds `struct_size` bytes.
        let options = unsafe {
            ffi::read_options(
                options,
                meshers_surface_options::defaults(),
                "the surface options",
            )
        }?;
        let bounds = [options.bounds_min, options.bounds_max];
        let mesh = build::surface(
            &field.inner,
            size.map(|size| &*size.inner),
            &options,
            bounds,
        )?;
        ffi::give(out, mesh);
        Ok(())
    })
}

/// Remesh a closed triangle surface through its signed distance.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_remesh_surface(
    points: *const f64,
    point_count: usize,
    triangles: *const u32,
    triangle_count: usize,
    size: *const meshers_field,
    options: *const meshers_surface_options,
    out: *mut *mut meshers_mesh,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes the address of a pointer it owns.
        let out = unsafe { ffi::out_slot(out) }?;
        // SAFETY: the caller provides `3 * point_count` coordinates.
        let points = unsafe { ffi::groups::<f64, 3>(points, point_count, "points") }?;
        // SAFETY: the caller provides `3 * triangle_count` indices.
        let triangles = unsafe { ffi::groups::<u32, 3>(triangles, triangle_count, "triangles") }?;
        // SAFETY: the caller passes NULL or a live field handle.
        let size = unsafe { ffi::optional_handle(size, "size") }?;
        // SAFETY: the caller passes a struct that holds `struct_size` bytes.
        let options = unsafe {
            ffi::read_options(
                options,
                meshers_surface_options::defaults(),
                "the surface options",
            )
        }?;
        let mesh = build::remesh(points, triangles, size.map(|size| &*size.inner), &options)?;
        ffi::give(out, mesh);
        Ok(())
    })
}

#[cfg(not(feature = "surface"))]
mod build {
    use super::meshers_surface_options;
    use crate::error::{Failure, Outcome};
    use crate::field::FieldImpl;
    use crate::mesh::meshers_mesh;
    use meshers_core::Point;

    const ABSENT: &str = "this build has no surface meshing: enable the `surface` feature";

    pub fn surface(
        _field: &FieldImpl,
        _size: Option<&FieldImpl>,
        _options: &meshers_surface_options,
        _bounds: [Point; 2],
    ) -> Outcome<meshers_mesh> {
        Err(Failure::unsupported(ABSENT))
    }

    pub fn remesh(
        _points: &[Point],
        _triangles: &[[u32; 3]],
        _size: Option<&FieldImpl>,
        _options: &meshers_surface_options,
    ) -> Outcome<meshers_mesh> {
        Err(Failure::unsupported(ABSENT))
    }
}

#[cfg(feature = "surface")]
mod build {
    use super::meshers_surface_options;
    use crate::error::{Failure, Outcome};
    use crate::ffi;
    use crate::field::{FieldImpl, triangle_distance};
    use crate::mesh::{meshers_diagnostics, meshers_mesh};
    use crate::monitor::{CHECK, CallState, EXTRACT, REMESH, Run};
    use crate::volume::{extent, or_default, workers};
    use meshers_core::implicit::ScalarField;
    use meshers_core::quads::Band;
    use meshers_core::triangles::{self, TriangleMesh};
    use meshers_core::{MeshingError, Point, remesh as remesher};
    use meshers_io::{CellType, Mesh};

    /// Extraction, then remeshing when asked, then the checks.
    pub fn surface(
        field: &FieldImpl,
        size: Option<&FieldImpl>,
        options: &meshers_surface_options,
        bounds: [Point; 2],
    ) -> Outcome<meshers_mesh> {
        let remeshes = options.remesh != 0;
        if size.is_some() && !remeshes {
            return Err(Failure::invalid("a size field needs remesh = 1"));
        }
        let threads = workers(options.threads);
        // The core surface functions do not check the thread count: this layer does.
        if threads > 256 {
            return Err(Failure::invalid("threads must be at most 256"));
        }
        let shortest = extent(bounds);
        let tolerance = or_default(options.tolerance, 0.01 * shortest);
        let lengths = remesher::Options {
            tolerance,
            min_length: or_default(options.min_length, 0.5 * tolerance),
            max_length: or_default(options.max_length, 0.25 * shortest),
            gradation: or_default(options.gradation, 0.3),
            iterations: options.iterations as usize,
            balanced: options.balanced != 0,
            fast: options.fast != 0,
        };
        let cells = options.cells as usize;
        let state = CallState::new(options.monitor, EXTRACT);
        let run = Run {
            field,
            state: &state,
            polls: true,
        };
        let size = size.map(|field| Run {
            field,
            state: &state,
            polls: false,
        });
        let band = Band {
            field: &run,
            bounds,
            levels: [f64::NEG_INFINITY, 0.],
        };
        let work = || -> Result<(TriangleMesh, f64, f64, f64), MeshingError> {
            let mut mesh = triangles::extract(&band, cells)?;
            if remeshes {
                state.stage(REMESH);
                let target = size.as_ref().map(|size| size as &dyn ScalarField);
                remesher::adapt_with_size(&mut mesh, &band, target, &lengths)?;
            }
            state.stage(CHECK);
            let (shape, volume) = triangles::validate(&mesh)?;
            let error = triangles::sampled_error(&mesh, &band)?;
            Ok((mesh, shape, volume, error))
        };
        // The surface code runs on the rayon pool it is called from. Zero threads
        // keeps the global pool, which uses every processor.
        let (mesh, shape, volume, error) = if options.threads == 0 {
            state.run(work)?
        } else {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .map_err(|error| Failure::failed(format!("no thread pool: {error}")))?;
            state.run(|| pool.install(work))?
        };
        if remeshes && (error.is_nan() || error > tolerance) {
            return Err(Failure::failed(format!(
                "sampled surface error {error} exceeds the tolerance {tolerance}; \
                 raise cells or iterations, or lower min_length"
            )));
        }
        let TriangleMesh {
            points,
            faces,
            labels,
        } = mesh;
        let cells = ffi::connectivity(&faces, points.len())?.into_flattened();
        // Labels 0 and 1 are the walls of the field, then come the six box faces.
        let regions = labels
            .into_iter()
            .map(|label| u32::from(label).saturating_sub(1))
            .collect();
        let data = Mesh {
            points,
            cell_type: CellType::Triangle,
            cells,
            regions,
            ..Mesh::default()
        };
        let mut mesh = meshers_mesh::new(data);
        mesh.diagnostics = meshers_diagnostics {
            empty: u8::from(mesh.data.cells.is_empty()),
            volume,
            minimum_quality: shape,
            maximum_surface_error: error,
            ..meshers_diagnostics::zeroed()
        };
        Ok(mesh)
    }

    /// The surface of the signed distance to the triangles, in their bounding
    /// box enlarged so the surface does not touch it.
    pub fn remesh(
        points: &[Point],
        triangles: &[[u32; 3]],
        size: Option<&FieldImpl>,
        options: &meshers_surface_options,
    ) -> Outcome<meshers_mesh> {
        let distance = triangle_distance(points, triangles)?;
        let mut bounds = [options.bounds_min, options.bounds_max];
        if bounds[0] == bounds[1] {
            let [lower, upper] = distance.bounds();
            let largest = (0..3)
                .map(|axis| upper[axis] - lower[axis])
                .fold(0., f64::max);
            let margin = or_default(options.max_length, 0.1 * largest);
            bounds = [lower.map(|x| x - margin), upper.map(|x| x + margin)];
        }
        surface(&FieldImpl::Triangles(distance), size, options, bounds)
    }
}
