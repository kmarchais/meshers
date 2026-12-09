//! Tetrahedral meshing of the solid of a field inside a box.
use crate::error::{Failure, Outcome, guard, meshers_status};
use crate::ffi::{self, Versioned};
use crate::field::{FieldImpl, meshers_field};
use crate::mesh::{Origin, meshers_diagnostics, meshers_mesh};
use crate::monitor::{CallState, Run, VOLUME, meshers_monitor};
use meshers_core::implicit::{self, Output, ScalarField};
use meshers_core::{available_threads, tet_adapt};
use meshers_io::{CellType, Mesh};
use std::sync::Arc;

/// `meshers_phase`.
pub const MESHERS_PHASE_INSIDE: u32 = 0;
pub const MESHERS_PHASE_OUTSIDE: u32 = 1;
pub const MESHERS_PHASE_BOTH: u32 = 2;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct meshers_volume_options {
    pub struct_size: u32,
    pub bounds_min: [f64; 3],
    pub bounds_max: [f64; 3],
    pub cells: [u32; 3],
    pub periodic: [u8; 3],
    pub phase: u32,
    pub order: u32,
    pub geometry_tolerance: f64,
    pub minimum_quality: f64,
    pub max_tetrahedra: u64,
    pub optimize_passes: u32,
    pub threads: u32,
    pub adapt: u8,
    pub min_length: f64,
    pub max_length: f64,
    pub gradation: f64,
    pub monitor: meshers_monitor,
}

// SAFETY: `repr(C)`, starts with `struct_size`, and holds integers, floats and a
// monitor made of an optional function pointer and a raw pointer.
unsafe impl Versioned for meshers_volume_options {}

impl meshers_volume_options {
    /// The unit box on a lattice of 24 cells, linear cells, no adaptation, all
    /// processors. A zero tolerance or length means "derive it from the box".
    pub(crate) fn defaults() -> Self {
        let core = implicit::Options::default();
        Self {
            struct_size: Self::size(),
            bounds_min: core.bounds[0],
            bounds_max: core.bounds[1],
            cells: [24; 3],
            periodic: [0; 3],
            phase: MESHERS_PHASE_INSIDE,
            order: 1,
            geometry_tolerance: 0.,
            minimum_quality: core.minimum_quality,
            max_tetrahedra: core.max_tetrahedra as u64,
            optimize_passes: core.optimize_passes as u32,
            threads: 0,
            adapt: 0,
            min_length: 0.,
            max_length: 0.,
            gradation: 0.,
            monitor: meshers_monitor::NONE,
        }
    }
}

/// `value`, or `fallback` when the caller left it at zero.
pub(crate) fn or_default(value: f64, fallback: f64) -> f64 {
    if value == 0. { fallback } else { value }
}

/// Shortest side of a box. NaN or negative for bounds the meshing code refuses.
pub(crate) fn extent(bounds: [[f64; 3]; 2]) -> f64 {
    (0..3)
        .map(|axis| bounds[1][axis] - bounds[0][axis])
        .fold(f64::INFINITY, |shortest, side| {
            if side.is_nan() || shortest.is_nan() {
                f64::NAN
            } else {
                shortest.min(side)
            }
        })
}

/// The worker count for a `threads` option, where zero asks for every processor.
pub(crate) fn workers(threads: u32) -> usize {
    if threads == 0 {
        available_threads()
    } else {
        threads as usize
    }
}

fn mesh_of(output: Output, origin: Origin) -> Outcome<meshers_mesh> {
    let Output {
        quadratic,
        mesh,
        boundary_tags,
        periodic_pairs,
        diagnostics,
    } = output;
    if boundary_tags.len() != mesh.surface.len() {
        return Err(Failure::failed(
            "the generated mesh has no tag for some boundary triangle",
        ));
    }
    // The vertices of the linear mesh are the first nodes of the quadratic one,
    // so the boundary triangles keep their corner indices.
    let boundary = ffi::connectivity(&mesh.surface, mesh.points.len())?;
    let (points, cell_type, cells, pairs) = match quadratic {
        Some(quadratic) => {
            let cells =
                ffi::connectivity(&quadratic.elements.tets, quadratic.elements.points.len())?;
            (
                quadratic.elements.points,
                CellType::Tet10,
                cells.into_flattened(),
                quadratic.periodic_pairs,
            )
        }
        None => {
            let cells = ffi::connectivity(&mesh.tets, mesh.points.len())?;
            (
                mesh.points,
                CellType::Tet4,
                cells.into_flattened(),
                periodic_pairs,
            )
        }
    };
    let [x, y, z] = pairs;
    let periodic = [
        ffi::connectivity(&x, points.len())?,
        ffi::connectivity(&y, points.len())?,
        ffi::connectivity(&z, points.len())?,
    ];
    let data = Mesh {
        points,
        cell_type,
        cells,
        boundary,
        boundary_tags: boundary_tags.into_iter().map(u32::from).collect(),
        ..Mesh::default()
    };
    Ok(meshers_mesh {
        data,
        periodic,
        diagnostics: meshers_diagnostics {
            empty: u8::from(diagnostics.empty),
            adaptation_abandoned: u8::from(diagnostics.adaptation_abandoned),
            volume: diagnostics.volume,
            minimum_quality: diagnostics.minimum_mmg_quality,
            maximum_surface_error: diagnostics.maximum_sampled_surface_error,
            maximum_coverage_error: diagnostics.maximum_sampled_coverage_error,
            defeaturing_moves: diagnostics.defeaturing_moves,
            removed_bridging_elements: diagnostics.removed_bridging_elements,
            ..meshers_diagnostics::zeroed()
        },
        origin: Some(origin),
    })
}

fn generate(
    field: &Arc<FieldImpl>,
    size: Option<&FieldImpl>,
    options: &meshers_volume_options,
) -> Outcome<meshers_mesh> {
    let (field, origin) = match options.phase {
        MESHERS_PHASE_INSIDE => (Arc::clone(field), Origin::Inside),
        MESHERS_PHASE_OUTSIDE => (
            Arc::new(FieldImpl::Complement(Arc::clone(field))),
            Origin::Outside,
        ),
        MESHERS_PHASE_BOTH => {
            return Err(Failure::unsupported(
                "MESHERS_PHASE_BOTH is reserved: mesh each phase with its own call",
            ));
        }
        other => {
            return Err(Failure::invalid(format!("{other} is not a meshers_phase")));
        }
    };
    let order = match options.order {
        1 => 1u8,
        2 => 2u8,
        other => {
            return Err(Failure::invalid(format!(
                "order must be 1 or 2, not {other}"
            )));
        }
    };
    let bounds = [options.bounds_min, options.bounds_max];
    let shortest = extent(bounds);
    let tolerance = or_default(options.geometry_tolerance, 0.01 * shortest);
    let adapt = (options.adapt != 0).then(|| tet_adapt::Options {
        tolerance,
        min_length: or_default(options.min_length, tolerance),
        max_length: or_default(options.max_length, 0.25 * shortest),
        gradation: or_default(options.gradation, 0.3),
        ..tet_adapt::Options::default()
    });
    let core = implicit::Options {
        bounds,
        cells: options.cells.map(|cells| cells as usize),
        periodic: options.periodic.map(|flag| flag != 0),
        geometry_tolerance: tolerance,
        minimum_quality: options.minimum_quality,
        max_tetrahedra: usize::try_from(options.max_tetrahedra).unwrap_or(usize::MAX),
        optimize_passes: options.optimize_passes as usize,
        threads: workers(options.threads),
        adapt,
        order,
        ..implicit::Options::default()
    };
    let state = CallState::new(options.monitor, VOLUME);
    let run = Run {
        field: &field,
        state: &state,
        polls: true,
    };
    let size = size.map(|field| Run {
        field,
        state: &state,
        polls: false,
    });
    let output = state.run(|| {
        implicit::generate_with_size(
            &run,
            size.as_ref().map(|size| size as &dyn ScalarField),
            core,
        )
    })?;
    mesh_of(output, origin)
}

/// Set the defaults of the volume options.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_volume_options_init(options: *mut meshers_volume_options) {
    // SAFETY: the caller passes NULL or the address of a `meshers_volume_options`.
    unsafe { ffi::init(options, meshers_volume_options::defaults()) };
}

/// Tetrahedra of the chosen phase inside the box.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_generate_volume(
    field: *const meshers_field,
    size: *const meshers_field,
    options: *const meshers_volume_options,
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
                meshers_volume_options::defaults(),
                "the volume options",
            )
        }?;
        let mesh = generate(&field.inner, size.map(|size| &*size.inner), &options)?;
        ffi::give(out, mesh);
        Ok(())
    })
}
