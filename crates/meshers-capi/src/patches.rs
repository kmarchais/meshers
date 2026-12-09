//! Remeshing of a triangle surface made of tagged patches, keeping their boundaries.
use crate::error::{Failure, guard, meshers_status};
use crate::ffi;
use crate::mesh::{meshers_diagnostics, meshers_mesh};
use crate::surface::meshers_surface_options;
use crate::volume::or_default;
use meshers_core::patch_remesh::{self, PatchSurface};
use meshers_io::{CellType, Mesh};

/// Remesh a triangle surface whose triangles carry patch tags, keeping the
/// boundaries between patches as sharp edges.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_remesh_patches(
    points: *const f64,
    point_count: usize,
    triangles: *const u32,
    triangle_count: usize,
    patches: *const u32,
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
        let patches = if patches.is_null() {
            vec![0; triangle_count]
        } else {
            // SAFETY: the caller provides `triangle_count` tags.
            unsafe { ffi::groups::<u32, 1>(patches, triangle_count, "patches") }?
                .iter()
                .map(|&[tag]| tag)
                .collect()
        };
        // SAFETY: the caller passes a struct that holds `struct_size` bytes.
        let options = unsafe {
            ffi::read_options(
                options,
                meshers_surface_options::defaults(),
                "the surface options",
            )
        }?;
        if !(options.max_length.is_finite() && options.max_length > 0.) {
            return Err(Failure::invalid(
                "set max_length, the longest target edge, for meshers_remesh_patches",
            ));
        }
        let lengths = patch_remesh::Options {
            max_length: options.max_length,
            min_length: or_default(options.min_length, 0.05 * options.max_length),
            tolerance: options.tolerance,
            gradation: or_default(options.gradation, 0.3),
            iterations: options.iterations as usize,
            feature_angle: options.feature_angle,
        };
        if options.iterations > 100 {
            return Err(Failure::invalid("iterations must be at most 100"));
        }
        let input = PatchSurface {
            points: points.to_vec(),
            triangles: triangles.iter().map(|t| t.map(|v| v as usize)).collect(),
            patches,
        };
        let (surface, report) = patch_remesh::remesh(&input, &lengths)?;
        let cells = ffi::connectivity(&surface.triangles, surface.points.len())?.into_flattened();
        let data = Mesh {
            points: surface.points,
            cell_type: CellType::Triangle,
            cells,
            regions: surface.patches,
            ..Mesh::default()
        };
        let mut mesh = meshers_mesh::new(data);
        mesh.diagnostics = meshers_diagnostics {
            empty: u8::from(mesh.data.cells.is_empty()),
            volume: report.volume.unwrap_or(0.),
            minimum_quality: report.minimum_quality,
            maximum_surface_error: report.maximum_error,
            maximum_coverage_error: report.maximum_coverage_error,
            ..meshers_diagnostics::zeroed()
        };
        ffi::give(out, mesh);
        Ok(())
    })
}
