//! The mesh object: arrays, diagnostics, region labelling and files.
use crate::error::{Failure, Outcome, guard, meshers_status, shield};
use crate::ffi::{self, Versioned};
use crate::field::{FieldImpl, meshers_field};
use meshers_core::fields::{interface_faces, label_regions};
use meshers_io::{CellType, Format, Mesh};
use std::ffi::{CStr, c_char};

/// `meshers_cell_type`: the node count of a cell.
pub const MESHERS_TRIANGLE: u32 = 3;
pub const MESHERS_TET4: u32 = 4;
pub const MESHERS_TET10: u32 = 10;

/// Boundary tags.
pub const MESHERS_TAG_WALL: u32 = 0;
pub const MESHERS_TAG_XMIN: u32 = 1;
pub const MESHERS_TAG_XMAX: u32 = 2;
pub const MESHERS_TAG_YMIN: u32 = 3;
pub const MESHERS_TAG_YMAX: u32 = 4;
pub const MESHERS_TAG_ZMIN: u32 = 5;
pub const MESHERS_TAG_ZMAX: u32 = 6;

/// `meshers_format`.
pub const MESHERS_FORMAT_AUTO: u32 = 0;
pub const MESHERS_FORMAT_VTU: u32 = 1;
pub const MESHERS_FORMAT_ABAQUS: u32 = 2;
pub const MESHERS_FORMAT_TECPLOT: u32 = 3;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct meshers_diagnostics {
    pub struct_size: u32,
    pub empty: u8,
    pub adaptation_abandoned: u8,
    pub volume: f64,
    pub minimum_quality: f64,
    pub maximum_surface_error: f64,
    pub maximum_coverage_error: f64,
    pub defeaturing_moves: usize,
    pub removed_bridging_elements: usize,
}

// SAFETY: `repr(C)`, starts with `struct_size`, and holds integers and floats.
unsafe impl Versioned for meshers_diagnostics {}

impl meshers_diagnostics {
    pub(crate) fn zeroed() -> Self {
        Self {
            struct_size: Self::size(),
            empty: 0,
            adaptation_abandoned: 0,
            volume: 0.,
            minimum_quality: 0.,
            maximum_surface_error: 0.,
            maximum_coverage_error: 0.,
            defeaturing_moves: 0,
            removed_bridging_elements: 0,
        }
    }
}

/// Where the cells of a volume mesh are, which decides how regions are labelled.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Origin {
    /// Generated where a field is negative.
    Inside,
    /// Generated where a field is positive.
    Outside,
}

/// `meshers_mesh`. The arrays are the ones the file formats take; fixed-size
/// arrays of numbers are laid out as the flat arrays the accessors return.
pub struct meshers_mesh {
    pub(crate) data: Mesh,
    pub(crate) periodic: [Vec<[u32; 2]>; 3],
    pub(crate) diagnostics: meshers_diagnostics,
    /// `None` for a mesh that is not a generated volume, such as a surface.
    pub(crate) origin: Option<Origin>,
}

impl meshers_mesh {
    // Only the surface functions call it.
    #[cfg_attr(not(feature = "surface"), allow(dead_code))]
    pub(crate) fn new(data: Mesh) -> Self {
        Self {
            data,
            periodic: [Vec::new(), Vec::new(), Vec::new()],
            diagnostics: meshers_diagnostics::zeroed(),
            origin: None,
        }
    }
}

fn cell_code(cell_type: CellType) -> u32 {
    match cell_type {
        CellType::Triangle => MESHERS_TRIANGLE,
        CellType::Tet4 => MESHERS_TET4,
        CellType::Tet10 => MESHERS_TET10,
    }
}

/// A property of a mesh, or `fallback` for a NULL handle.
unsafe fn read<T: Copy>(
    mesh: *const meshers_mesh,
    fallback: T,
    get: impl FnOnce(&meshers_mesh) -> T,
) -> T {
    shield(fallback, || {
        // SAFETY: the caller passes NULL or a live mesh that no thread modifies.
        match unsafe { ffi::optional_handle(mesh, "mesh") } {
            Ok(Some(mesh)) => get(mesh),
            // NULL or misaligned: the accessors cannot report a failure.
            _ => fallback,
        }
    })
}

/// The address of an array, NULL when it is empty.
fn address<T, U>(items: &[T]) -> *const U {
    if items.is_empty() {
        std::ptr::null()
    } else {
        items.as_ptr().cast::<U>()
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_point_count(mesh: *const meshers_mesh) -> usize {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe { read(mesh, 0, |mesh| mesh.data.points.len()) }
}

/// `3 * point_count` coordinates.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_points(mesh: *const meshers_mesh) -> *const f64 {
    // SAFETY: the caller passes NULL or a live mesh handle. An array of
    // `[f64; 3]` is a flat array of coordinates.
    unsafe { read(mesh, std::ptr::null(), |mesh| address(&mesh.data.points)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_cell_type(mesh: *const meshers_mesh) -> u32 {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe { read(mesh, 0, |mesh| cell_code(mesh.data.cell_type)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_cell_count(mesh: *const meshers_mesh) -> usize {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe { read(mesh, 0, |mesh| mesh.data.cell_count()) }
}

/// `nodes_per_cell * cell_count` node indices.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_cells(mesh: *const meshers_mesh) -> *const u32 {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe { read(mesh, std::ptr::null(), |mesh| address(&mesh.data.cells)) }
}

/// One id per cell, or NULL when the mesh has no regions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_cell_regions(mesh: *const meshers_mesh) -> *const u32 {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe { read(mesh, std::ptr::null(), |mesh| address(&mesh.data.regions)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_boundary_count(mesh: *const meshers_mesh) -> usize {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe { read(mesh, 0, |mesh| mesh.data.boundary.len()) }
}

/// `3 * boundary_count` node indices.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_boundary_triangles(mesh: *const meshers_mesh) -> *const u32 {
    // SAFETY: the caller passes NULL or a live mesh handle. An array of
    // `[u32; 3]` is a flat array of indices.
    unsafe { read(mesh, std::ptr::null(), |mesh| address(&mesh.data.boundary)) }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_boundary_tags(mesh: *const meshers_mesh) -> *const u32 {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe {
        read(mesh, std::ptr::null(), |mesh| {
            address(&mesh.data.boundary_tags)
        })
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_interface_count(mesh: *const meshers_mesh) -> usize {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe { read(mesh, 0, |mesh| mesh.data.interfaces.len()) }
}

/// `3 * interface_count` node indices.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_interface_triangles(mesh: *const meshers_mesh) -> *const u32 {
    // SAFETY: the caller passes NULL or a live mesh handle. An array of
    // `[u32; 3]` is a flat array of indices.
    unsafe {
        read(mesh, std::ptr::null(), |mesh| {
            address(&mesh.data.interfaces)
        })
    }
}

/// `2 * interface_count` region ids, the lower id of each face first.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_interface_regions(mesh: *const meshers_mesh) -> *const u32 {
    // SAFETY: the caller passes NULL or a live mesh handle. An array of
    // `[u32; 2]` is a flat array of ids.
    unsafe {
        read(mesh, std::ptr::null(), |mesh| {
            address(&mesh.data.interface_regions)
        })
    }
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_periodic_pair_count(
    mesh: *const meshers_mesh,
    axis: u32,
) -> usize {
    // SAFETY: the caller passes NULL or a live mesh handle.
    unsafe {
        read(mesh, 0, |mesh| {
            mesh.periodic.get(axis as usize).map_or(0, Vec::len)
        })
    }
}

/// `2 * count` node indices: pairs of nodes on the two opposite faces of an axis.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_periodic_pairs(
    mesh: *const meshers_mesh,
    axis: u32,
) -> *const u32 {
    // SAFETY: the caller passes NULL or a live mesh handle. An array of
    // `[u32; 2]` is a flat array of indices.
    unsafe {
        read(mesh, std::ptr::null(), |mesh| {
            mesh.periodic
                .get(axis as usize)
                .map_or(std::ptr::null(), |pairs| address(pairs.as_slice()))
        })
    }
}

/// Diagnostics of a generated mesh, zero for other meshes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_diagnostics(
    mesh: *const meshers_mesh,
    out: *mut meshers_diagnostics,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live mesh handle.
        let mesh = unsafe { ffi::handle(mesh, "mesh") }?;
        // SAFETY: the caller passes a struct that holds the `struct_size` bytes
        // it wrote there.
        unsafe { ffi::write_sized(out, mesh.diagnostics, "the diagnostics") }
    })
}

/// Label each cell with the particle that holds its centroid and collect the
/// faces between cells of different particles.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_label_regions(
    mesh: *mut meshers_mesh,
    field: *const meshers_field,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live mesh no other thread is using.
        let mesh = unsafe { ffi::handle_mut(mesh, "mesh") }?;
        // SAFETY: the caller passes a live field handle.
        let field = unsafe { ffi::handle(field, "field") }?;
        let FieldImpl::Particles(particles) = &*field.inner else {
            return Err(Failure::invalid(
                "the field must come from meshers_particles_field",
            ));
        };
        // A cell of a mesh of the particles belongs to its nearest particle even
        // when the flat facets leave its centroid just outside the curved wall.
        // A cell of the complement belongs to none.
        let outside = match mesh.origin {
            Some(Origin::Inside) => f64::INFINITY,
            Some(Origin::Outside) => f64::NEG_INFINITY,
            None => {
                return Err(Failure::invalid(
                    "regions are labelled on a volume mesh from meshers_generate_volume",
                ));
            }
        };
        let nodes = mesh.data.cell_type.nodes();
        let corners: Vec<[usize; 4]> = mesh
            .data
            .cells
            .chunks_exact(nodes)
            .map(|cell| std::array::from_fn(|corner| cell[corner] as usize))
            .collect();
        let regions = label_regions(&mesh.data.points, &corners, particles, outside)?;
        // Faces on opposite sides of a periodic seam are one face.
        let pairs = mesh.periodic.each_ref().map(|axis| {
            axis.iter()
                .map(|pair| pair.map(|node| node as usize))
                .collect()
        });
        let faces = interface_faces(&corners, &regions, &pairs)?;
        // The nodes come from 32-bit connectivity.
        mesh.data.interfaces = faces
            .iter()
            .map(|face| face.nodes.map(|node| node as u32))
            .collect();
        mesh.data.interface_regions = faces.iter().map(|face| face.regions).collect();
        mesh.data.regions = regions;
        Ok(())
    })
}

/// Release a mesh. NULL is ignored.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_free(mesh: *mut meshers_mesh) {
    shield((), || {
        // SAFETY: the caller passes NULL or a mesh it has not freed yet.
        unsafe { ffi::release(mesh) };
    });
}

/// A UTF-8 path given as a C string.
unsafe fn path<'a>(pointer: *const c_char) -> Outcome<&'a str> {
    if pointer.is_null() {
        return Err(Failure::invalid("path is NULL"));
    }
    // SAFETY: the caller passes a NUL-terminated string that outlives the call.
    unsafe { CStr::from_ptr(pointer) }
        .to_str()
        .map_err(|_| Failure::invalid("path is not UTF-8"))
}

fn format(code: u32) -> Outcome<Option<Format>> {
    Ok(Some(match code {
        MESHERS_FORMAT_AUTO => return Ok(None),
        MESHERS_FORMAT_VTU => Format::Vtu,
        MESHERS_FORMAT_ABAQUS => Format::Abaqus,
        MESHERS_FORMAT_TECPLOT => Format::Tecplot,
        other => {
            return Err(Failure::invalid(format!("{other} is not a meshers_format")));
        }
    }))
}

/// Write a mesh to a file.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_mesh_write(
    mesh: *const meshers_mesh,
    path_text: *const c_char,
    format_code: u32,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live mesh handle.
        let mesh = unsafe { ffi::handle(mesh, "mesh") }?;
        // SAFETY: the caller passes a NUL-terminated string.
        let path = unsafe { path(path_text) }?;
        meshers_io::write_file_with_pairs(
            &mesh.data,
            path,
            format(format_code)?,
            mesh.periodic.each_ref().map(Vec::as_slice),
        )?;
        Ok(())
    })
}
