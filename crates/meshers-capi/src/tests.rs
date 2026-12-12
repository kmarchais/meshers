//! The interface, called the way a C program calls it.
// Every pointer below is a local of its test or comes from the library, and the
// arrays have the sizes the calls state. Repeating that above each call would
// bury the tests.
#![allow(clippy::undocumented_unsafe_blocks)]

use crate::error::last_error;
use crate::field::FieldImpl;
use crate::metrics::measure;
use crate::*;
use meshers_core::fields::ParticleSet;
use meshers_core::implicit::ScalarField;
use std::f64::consts::PI;
use std::ffi::{CStr, CString, c_char, c_int, c_void};
use std::mem::{offset_of, size_of};
use std::ptr::{null, null_mut};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// A ball, as the user data of a field callback.
struct Ball {
    center: [f64; 3],
    radius: f64,
    calls: AtomicUsize,
    /// Returned by the callback when not zero.
    fail: c_int,
}

impl Ball {
    fn new(center: [f64; 3], radius: f64) -> Self {
        Self {
            center,
            radius,
            calls: AtomicUsize::new(0),
            fail: 0,
        }
    }
}

unsafe extern "C" fn ball_distance(
    user: *mut c_void,
    count: usize,
    points: *const f64,
    values: *mut f64,
    gradients: *mut f64,
) -> c_int {
    let ball = unsafe { &*user.cast::<Ball>() };
    ball.calls.fetch_add(1, Ordering::Relaxed);
    if ball.fail != 0 {
        return ball.fail;
    }
    let points = unsafe { std::slice::from_raw_parts(points.cast::<[f64; 3]>(), count) };
    for (index, point) in points.iter().enumerate() {
        let offset: [f64; 3] = std::array::from_fn(|axis| point[axis] - ball.center[axis]);
        let distance = offset.iter().map(|x| x * x).sum::<f64>().sqrt();
        unsafe { values.add(index).write(distance - ball.radius) };
        if !gradients.is_null() {
            for (axis, component) in offset.iter().enumerate() {
                let slope = component / distance.max(1e-300);
                unsafe { gradients.add(3 * index + axis).write(slope) };
            }
        }
    }
    0
}

fn callback_options(ball: &Ball) -> meshers_callback_field {
    let mut options = meshers_callback_field {
        struct_size: 0,
        evaluate: None,
        user: null_mut(),
        has_gradient: 9,
        thread_safe: 9,
    };
    unsafe { meshers_callback_field_init(&mut options) };
    assert_eq!(
        options.struct_size as usize,
        size_of::<meshers_callback_field>()
    );
    assert_eq!((options.has_gradient, options.thread_safe), (0, 0));
    options.evaluate = Some(ball_distance);
    options.user = std::ptr::from_ref(ball).cast_mut().cast();
    options
}

fn callback_field(ball: &Ball, has_gradient: bool, thread_safe: bool) -> *mut meshers_field {
    let mut options = callback_options(ball);
    options.has_gradient = u8::from(has_gradient);
    options.thread_safe = u8::from(thread_safe);
    let mut field = null_mut();
    let status = unsafe { meshers_field_from_callback(&options, &mut field) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    assert!(!field.is_null());
    field
}

#[test]
fn automatic_volume_workers_follow_the_core_default() {
    assert_eq!(
        crate::volume::workers(volume_options().threads),
        meshers_core::AUTO_THREADS
    );
    assert_eq!(crate::volume::workers(3), 3);
}

fn volume_options() -> meshers_volume_options {
    let mut options = meshers_volume_options::defaults();
    options.struct_size = 0;
    options.cells = [0; 3];
    unsafe { meshers_volume_options_init(&mut options) };
    assert_eq!(
        options.struct_size as usize,
        size_of::<meshers_volume_options>()
    );
    assert_eq!(options.cells, [24; 3]);
    options
}

/// What a monitor saw.
struct Probe {
    calls: AtomicUsize,
    wrong: AtomicBool,
    cancel: c_int,
}

unsafe extern "C" fn probe_volume(user: *mut c_void, stage: *const c_char, fraction: f64) -> c_int {
    let probe = unsafe { &*user.cast::<Probe>() };
    probe.calls.fetch_add(1, Ordering::Relaxed);
    let label = unsafe { CStr::from_ptr(stage) }.to_bytes();
    if label != b"volume" || fraction >= 0. {
        probe.wrong.store(true, Ordering::Relaxed);
    }
    probe.cancel
}

fn monitor(probe: &Probe) -> meshers_monitor {
    meshers_monitor {
        poll: Some(probe_volume),
        user: std::ptr::from_ref(probe).cast_mut().cast(),
    }
}

unsafe fn array<'a, T>(pointer: *const T, count: usize) -> &'a [T] {
    if count == 0 {
        return &[];
    }
    assert!(!pointer.is_null());
    unsafe { std::slice::from_raw_parts(pointer, count) }
}

/// The arrays of a mesh, through the accessors.
struct View<'a> {
    points: &'a [[f64; 3]],
    cells: &'a [u32],
    regions: &'a [u32],
    boundary: &'a [[u32; 3]],
    tags: &'a [u32],
    interfaces: &'a [[u32; 3]],
    interface_regions: &'a [[u32; 2]],
}

fn view<'a>(mesh: *const meshers_mesh) -> View<'a> {
    unsafe {
        let nodes = meshers_mesh_cell_type(mesh) as usize;
        let cells = meshers_mesh_cell_count(mesh);
        let regions = meshers_mesh_cell_regions(mesh);
        let boundary = meshers_mesh_boundary_count(mesh);
        let interfaces = meshers_mesh_interface_count(mesh);
        View {
            points: array(
                meshers_mesh_points(mesh).cast(),
                meshers_mesh_point_count(mesh),
            ),
            cells: array(meshers_mesh_cells(mesh), nodes * cells),
            regions: array(regions, if regions.is_null() { 0 } else { cells }),
            boundary: array(meshers_mesh_boundary_triangles(mesh).cast(), boundary),
            tags: array(meshers_mesh_boundary_tags(mesh), boundary),
            interfaces: array(meshers_mesh_interface_triangles(mesh).cast(), interfaces),
            interface_regions: array(meshers_mesh_interface_regions(mesh).cast(), interfaces),
        }
    }
}

fn diagnostics(mesh: *const meshers_mesh) -> meshers_diagnostics {
    let mut diagnostics = meshers_diagnostics::zeroed();
    let status = unsafe { meshers_mesh_diagnostics(mesh, &mut diagnostics) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    assert_eq!(
        diagnostics.struct_size as usize,
        size_of::<meshers_diagnostics>()
    );
    diagnostics
}

fn metrics(mesh: *const meshers_mesh) -> meshers_surface_metrics {
    let mut metrics = measure(&[], &[]);
    let status = unsafe { meshers_surface_metrics_compute(mesh, &mut metrics) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    metrics
}

fn close(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance
}

fn triangle_area(points: &[[f64; 3]], triangle: [u32; 3]) -> f64 {
    let [a, b, c] = triangle.map(|node| points[node as usize]);
    let (u, v) = (meshers_core::sub(b, a), meshers_core::sub(c, a));
    0.5 * meshers_core::norm(meshers_core::cross(u, v))
}

/// The corners of the unit tetrahedron.
const CORNERS: [[f64; 3]; 4] = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];

/// A mesh handle on given arrays, as the library hands them out.
fn mesh_of(
    points: &[[f64; 3]],
    cell_type: meshers_io::CellType,
    cells: &[u32],
) -> *mut meshers_mesh {
    let data = meshers_io::Mesh {
        points: points.to_vec(),
        cell_type,
        cells: cells.to_vec(),
        ..meshers_io::Mesh::default()
    };
    data.validate().unwrap();
    Box::into_raw(Box::new(meshers_mesh::new(data)))
}

/// The particle set behind a field made by `meshers_particles_field`.
fn particle_set<'a>(field: *const meshers_field) -> &'a ParticleSet {
    match unsafe { &*(*field).inner } {
        FieldImpl::Particles(set) => set,
        _ => panic!("not a particle field"),
    }
}

#[test]
fn the_library_reports_its_version() {
    assert_eq!(meshers_abi_version(), 2);
    let version = unsafe { CStr::from_ptr(meshers_version()) };
    assert_eq!(version.to_str().unwrap(), env!("CARGO_PKG_VERSION"));
    assert_eq!(
        meshers_has_surface_meshing(),
        u8::from(cfg!(feature = "surface"))
    );
    assert!(!meshers_last_error().is_null());
}

/// The sizes and offsets a C compiler gives the structs of the header on a
/// 64-bit target. The C++ example asserts the same numbers.
#[cfg(target_pointer_width = "64")]
#[test]
fn structs_have_the_layout_of_the_header() {
    assert_eq!(size_of::<meshers_monitor>(), 16);
    assert_eq!(size_of::<meshers_callback_field>(), 32);
    assert_eq!(offset_of!(meshers_callback_field, evaluate), 8);
    assert_eq!(offset_of!(meshers_callback_field, has_gradient), 24);
    assert_eq!(size_of::<meshers_grid>(), 96);
    assert_eq!(offset_of!(meshers_grid, value_type), 16);
    assert_eq!(offset_of!(meshers_grid, dims), 24);
    assert_eq!(offset_of!(meshers_grid, spacing), 72);
    assert_eq!(size_of::<meshers_diagnostics>(), 56);
    assert_eq!(offset_of!(meshers_diagnostics, volume), 8);
    assert_eq!(offset_of!(meshers_diagnostics, defeaturing_moves), 40);
    assert_eq!(size_of::<meshers_volume_options>(), 160);
    assert_eq!(offset_of!(meshers_volume_options, cells), 56);
    assert_eq!(offset_of!(meshers_volume_options, phase), 72);
    assert_eq!(offset_of!(meshers_volume_options, max_tetrahedra), 96);
    assert_eq!(offset_of!(meshers_volume_options, adapt), 112);
    assert_eq!(offset_of!(meshers_volume_options, monitor), 144);
    assert_eq!(size_of::<meshers_surface_options>(), 136);
    assert_eq!(offset_of!(meshers_surface_options, remesh), 60);
    assert_eq!(offset_of!(meshers_surface_options, tolerance), 64);
    assert_eq!(offset_of!(meshers_surface_options, threads), 104);
    assert_eq!(offset_of!(meshers_surface_options, monitor), 112);
    assert_eq!(offset_of!(meshers_surface_options, feature_angle), 128);
    assert_eq!(size_of::<meshers_surface_metrics>(), 128);
    assert_eq!(offset_of!(meshers_surface_metrics, edge_min), 24);
    assert_eq!(
        offset_of!(meshers_surface_metrics, euler_characteristic),
        112
    );
    assert_eq!(offset_of!(meshers_surface_metrics, closed), 120);
}

#[test]
fn callback_fields_give_values_and_gradients() {
    let ball = Ball::new([0.5; 3], 0.25);
    let field = callback_field(&ball, true, true);
    let inner = unsafe { &(*field).inner };
    assert!(inner.has_gradient());
    let Ok((values, gradients)) = inner.values_and_gradients(&[[0.5; 3], [1.0, 0.5, 0.5]]) else {
        panic!("the callback stopped");
    };
    assert_eq!(values, [-0.25, 0.25]);
    assert_eq!(gradients[1], Some([1., 0., 0.]));
    unsafe { meshers_field_free(field) };
}

#[test]
fn an_older_struct_size_keeps_the_defaults_of_missing_fields() {
    let ball = Ball::new([0.; 3], 1.);
    let mut options = callback_options(&ball);
    options.has_gradient = 1;
    options.thread_safe = 1;
    // A caller built against a header that ended before `has_gradient`.
    options.struct_size = offset_of!(meshers_callback_field, has_gradient) as u32;
    let mut field = null_mut();
    assert_eq!(
        unsafe { meshers_field_from_callback(&options, &mut field) },
        MESHERS_OK
    );
    // The missing has_gradient keeps its default: no analytic gradient.
    let inner = unsafe { &(*field).inner };
    assert!(!inner.has_gradient());
    assert_eq!(inner.value([2., 0., 0.]).ok(), Some(1.));
    unsafe { meshers_field_free(field) };

    // Without a size the struct cannot be read at all.
    options.struct_size = 0;
    let mut field = std::ptr::dangling_mut();
    assert_eq!(
        unsafe { meshers_field_from_callback(&options, &mut field) },
        MESHERS_INVALID_ARGUMENT
    );
    assert!(field.is_null());
    assert!(last_error().contains("struct_size"), "{}", last_error());

    // Results are written up to the size the caller states, and no further.
    let triangles = [0u32, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3];
    let surface = mesh_of(&CORNERS, meshers_io::CellType::Triangle, &triangles);
    let mut partial = measure(&[], &[]);
    partial.struct_size = offset_of!(meshers_surface_metrics, edge_min) as u32;
    partial.area = -1.;
    assert_eq!(
        unsafe { meshers_surface_metrics_compute(surface, &mut partial) },
        MESHERS_OK
    );
    assert_eq!((partial.points, partial.triangles), (4, 4));
    assert_eq!(partial.area, -1.);
    assert_eq!(
        partial.struct_size as usize,
        offset_of!(meshers_surface_metrics, edge_min)
    );
    // A caller built against a newer header, with a field this library does not
    // know: struct_size comes back as the bytes written, and the new field is
    // left alone.
    #[repr(C)]
    struct Newer {
        metrics: meshers_surface_metrics,
        extra: f64,
    }
    let mut newer = Newer {
        metrics: measure(&[], &[]),
        extra: -1.,
    };
    newer.metrics.struct_size = size_of::<Newer>() as u32;
    assert_eq!(
        unsafe { meshers_surface_metrics_compute(surface, (&raw mut newer).cast()) },
        MESHERS_OK
    );
    assert_eq!(
        newer.metrics.struct_size as usize,
        size_of::<meshers_surface_metrics>()
    );
    assert_eq!((newer.metrics.points, newer.extra), (4, -1.));
    unsafe { meshers_mesh_free(surface) };
}

#[test]
fn a_callback_sphere_is_meshed() {
    let radius = 0.3;
    let ball = Ball::new([0.5; 3], radius);
    // No gradient and not thread safe: the library differentiates the values
    // and serialises the calls of its two workers.
    let field = callback_field(&ball, false, false);
    let probe = Probe {
        calls: AtomicUsize::new(0),
        wrong: AtomicBool::new(false),
        cancel: 0,
    };
    let mut options = volume_options();
    options.cells = [12; 3];
    options.threads = 2;
    options.monitor = monitor(&probe);
    let mut mesh = null_mut();
    let status = unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    assert!(ball.calls.load(Ordering::Relaxed) > 0);
    assert!(probe.calls.load(Ordering::Relaxed) > 0);
    assert!(!probe.wrong.load(Ordering::Relaxed));

    assert_eq!(unsafe { meshers_mesh_cell_type(mesh) }, MESHERS_TET4);
    let arrays = view(mesh);
    assert!(!arrays.cells.is_empty());
    let mut volume = 0.;
    for cell in arrays.cells.as_chunks::<4>().0 {
        let corners: [[f64; 3]; 4] =
            std::array::from_fn(|corner| arrays.points[cell[corner] as usize]);
        let signed = meshers_core::determinant(corners) / 6.;
        assert!(signed > 0.);
        volume += signed;
    }
    let exact = 4. / 3. * PI * radius * radius * radius;
    assert!(close(volume, exact, 0.06 * exact), "{volume} vs {exact}");
    let report = diagnostics(mesh);
    assert!(close(report.volume, volume, 1e-9));
    assert_eq!((report.empty, report.adaptation_abandoned), (0, 0));
    assert!(report.minimum_quality > 0. && report.minimum_quality <= 1.);
    // The ball does not touch the box: every boundary triangle is on the wall.
    assert!(!arrays.boundary.is_empty());
    assert!(arrays.tags.iter().all(|&tag| tag == MESHERS_TAG_WALL));
    assert!(
        arrays
            .boundary
            .iter()
            .flatten()
            .all(|&node| (node as usize) < arrays.points.len())
    );
    assert!(arrays.regions.is_empty() && arrays.interfaces.is_empty());
    for axis in [0, 1, 2, 7] {
        assert_eq!(unsafe { meshers_mesh_periodic_pair_count(mesh, axis) }, 0);
        assert!(unsafe { meshers_mesh_periodic_pairs(mesh, axis) }.is_null());
    }
    unsafe {
        meshers_mesh_free(mesh);
        meshers_field_free(field);
    }
}

#[test]
fn callbacks_and_monitors_cancel() {
    let mut ball = Ball::new([0.5; 3], 0.3);
    ball.fail = 7;
    let field = callback_field(&ball, true, true);
    let mut options = volume_options();
    options.cells = [8; 3];
    options.threads = 1;
    let mut mesh = std::ptr::dangling_mut();
    let status = unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_CANCELLED, "{}", last_error());
    assert!(mesh.is_null());
    assert!(last_error().contains('7'), "{}", last_error());
    // The same goes for a direct evaluation.
    assert!(unsafe { &(*field).inner }.value([0.; 3]).is_err());
    unsafe { meshers_field_free(field) };

    let ball = Ball::new([0.5; 3], 0.3);
    let field = callback_field(&ball, true, true);
    let probe = Probe {
        calls: AtomicUsize::new(0),
        wrong: AtomicBool::new(false),
        cancel: 1,
    };
    options.monitor = monitor(&probe);
    let status = unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_CANCELLED, "{}", last_error());
    assert!(mesh.is_null());
    // The first refusal is final: the monitor is not asked again.
    assert_eq!(probe.calls.load(Ordering::Relaxed), 1);
    assert!(!probe.wrong.load(Ordering::Relaxed));
    unsafe { meshers_field_free(field) };
}

#[test]
fn a_sphere_pack_is_meshed_labelled_and_written() {
    let mut particles = null_mut();
    assert_eq!(
        unsafe { meshers_particles_create(&mut particles) },
        MESHERS_OK
    );
    let centers = [0.4, 0.5, 0.5, 0.6, 0.5, 0.5];
    let radii = [0.25, 0.25];
    let ids = [10u32, 20];
    let status = unsafe {
        meshers_particles_add_spheres(particles, centers.as_ptr(), radii.as_ptr(), ids.as_ptr(), 2)
    };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    // The reserved id is refused and nothing is added.
    let reserved = [MESHERS_NO_ID];
    let status = unsafe {
        meshers_particles_add_spheres(
            particles,
            centers.as_ptr(),
            radii.as_ptr(),
            reserved.as_ptr(),
            1,
        )
    };
    assert_eq!(status, MESHERS_INVALID_ARGUMENT);
    let mut field = null_mut();
    assert_eq!(
        unsafe { meshers_particles_field(particles, &mut field) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    // The field has its own copy of the particles.
    unsafe { meshers_particles_free(particles) };

    let points = [[0.3, 0.5, 0.5], [0.7, 0.5, 0.5], [0.5, 0.5, 3.]];
    let set = particle_set(field);
    let (values, owners) = set.nearest_batch(&points);
    let (_, gradients) = set.values_and_gradients(&points);
    assert!(close(values[0], -0.15, 1e-12) && close(values[1], -0.15, 1e-12));
    let (left, right) = (gradients[0].unwrap()[0], gradients[1].unwrap()[0]);
    assert!(close(left, -1., 1e-12) && close(right, 1., 1e-12));
    // Far from every particle the field is capped at the reach, here the largest
    // radius, and no particle is named.
    assert_eq!(values[2], 0.25);
    assert_eq!(owners, [10, 20, MESHERS_NO_ID]);

    let mut options = volume_options();
    options.cells = [16; 3];
    options.geometry_tolerance = 0.02;
    options.threads = 2;
    let mut mesh = null_mut();
    let status = unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    assert_eq!(
        unsafe { meshers_mesh_label_regions(mesh, field) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    let arrays = view(mesh);
    assert_eq!(arrays.regions.len(), arrays.cells.len() / 4);
    assert!(arrays.regions.iter().all(|region| ids.contains(region)));
    assert!(ids.iter().all(|id| arrays.regions.contains(id)));
    // The spheres overlap by d = 0.3: they meet on a disc of area pi (r d - d^2 / 4)
    // in the plane x = 0.5. The interface follows cell faces near that plane.
    assert!(!arrays.interfaces.is_empty());
    assert!(
        arrays
            .interface_regions
            .iter()
            .all(|pair| *pair == [10, 20])
    );
    let spacing = 1. / 16.;
    assert!(arrays.interfaces.iter().flatten().all(|&node| close(
        arrays.points[node as usize][0],
        0.5,
        3. * spacing
    )));
    let area: f64 = arrays
        .interfaces
        .iter()
        .map(|&triangle| triangle_area(arrays.points, triangle))
        .sum();
    let disc = PI * (0.25 * 0.3 - 0.3 * 0.3 / 4.);
    assert!(area > 0.7 * disc && area < 2. * disc, "{area} vs {disc}");

    let directory = std::env::temp_dir().join(format!("meshers-capi-test-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let file = |name: &str| CString::new(directory.join(name).to_str().unwrap()).unwrap();
    for name in ["pack.vtu", "pack.inp", "pack.dat", "pack.tec"] {
        let path = file(name);
        let status = unsafe { meshers_mesh_write(mesh, path.as_ptr(), MESHERS_FORMAT_AUTO) };
        assert_eq!(status, MESHERS_OK, "{name}: {}", last_error());
        assert!(std::fs::metadata(directory.join(name)).unwrap().len() > 0);
    }
    // Tecplot keeps the regions as zones.
    let zones = std::fs::read_to_string(directory.join("pack.dat")).unwrap();
    for id in ids {
        assert!(zones.contains(&format!("ZONE T=\"region_{id}\", N=")));
    }
    let unknown = file("pack.data");
    assert_eq!(
        unsafe { meshers_mesh_write(mesh, unknown.as_ptr(), MESHERS_FORMAT_AUTO) },
        MESHERS_UNSUPPORTED
    );
    assert_eq!(
        unsafe { meshers_mesh_write(mesh, unknown.as_ptr(), MESHERS_FORMAT_VTU) },
        MESHERS_OK
    );
    assert_eq!(
        unsafe { meshers_mesh_write(mesh, unknown.as_ptr(), 99) },
        MESHERS_INVALID_ARGUMENT
    );

    // Abaqus keeps the interface as a node set and a surface on each side.
    let input = std::fs::read_to_string(directory.join("pack.inp")).unwrap();
    assert!(input.contains("*NSET, NSET=INTERFACE_10_20"));
    assert!(input.contains("NAME=INTERFACE_10_20") && input.contains("NAME=INTERFACE_20_10"));
    // The boundary triangles are one closed, oriented shell that encloses the
    // volume of the cells.
    let shell = measure(arrays.points, arrays.boundary.as_flattened());
    assert_eq!(shell.triangles, arrays.boundary.len());
    assert_eq!((shell.closed, shell.oriented, shell.components), (1, 1, 1));
    assert_eq!((shell.boundary_edges, shell.non_manifold_edges), (0, 0));
    assert_eq!(shell.euler_characteristic, 2);
    let report = diagnostics(mesh);
    assert!(
        close(shell.volume, report.volume, 1e-4 * report.volume),
        "{} vs {}",
        shell.volume,
        report.volume
    );
    std::fs::remove_dir_all(&directory).unwrap();

    // Surface metrics are for triangle meshes.
    let mut refused = measure(&[], &[]);
    assert_eq!(
        unsafe { meshers_surface_metrics_compute(mesh, &mut refused) },
        MESHERS_INVALID_ARGUMENT
    );
    unsafe {
        meshers_mesh_free(mesh);
        meshers_field_free(field);
    }
}

#[test]
fn spheres_that_share_an_id_are_one_body() {
    // A and B share id 1 and overlap; B overlaps C, id 2. Equal radii put the
    // crease inside the clump on the plane x = 0.36 and the one between the clump
    // and C on the plane x = 0.64.
    let mut particles = null_mut();
    assert_eq!(
        unsafe { meshers_particles_create(&mut particles) },
        MESHERS_OK
    );
    let centers = [0.22, 0.5, 0.5, 0.5, 0.5, 0.5, 0.78, 0.5, 0.5];
    let radii = [0.2; 3];
    let ids = [1u32, 1, 2];
    let status = unsafe {
        meshers_particles_add_spheres(particles, centers.as_ptr(), radii.as_ptr(), ids.as_ptr(), 3)
    };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let mut field = null_mut();
    assert_eq!(
        unsafe { meshers_particles_field(particles, &mut field) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    unsafe { meshers_particles_free(particles) };

    // Both spheres of the clump report its id.
    let points = [[0.22, 0.5, 0.5], [0.5, 0.5, 0.5], [0.78, 0.5, 0.5]];
    let (values, owners) = particle_set(field).nearest_batch(&points);
    assert_eq!(values, [-0.2; 3]);
    assert_eq!(owners, [1, 1, 2]);

    let mut options = volume_options();
    options.cells = [24; 3];
    options.geometry_tolerance = 0.02;
    options.threads = 2;
    let mut mesh = null_mut();
    let status = unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    assert_eq!(
        unsafe { meshers_mesh_label_regions(mesh, field) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    let arrays = view(mesh);
    // Two regions, and one interface: between the clump and C, none inside the clump.
    assert!(arrays.regions.iter().all(|region| [1, 2].contains(region)));
    assert!(arrays.regions.contains(&1) && arrays.regions.contains(&2));
    assert!(!arrays.interfaces.is_empty());
    assert!(arrays.interface_regions.iter().all(|pair| *pair == [1, 2]));
    let spacing = 1. / 24.;
    assert!(arrays.interfaces.iter().flatten().all(|&node| close(
        arrays.points[node as usize][0],
        0.64,
        3. * spacing
    )));
    // Only a generated volume mesh is labelled: not a surface, nor cells handed
    // over as arrays.
    for (cell_type, cells) in [
        (meshers_io::CellType::Triangle, &[0, 1, 2][..]),
        (meshers_io::CellType::Tet4, &[0, 1, 2, 3][..]),
    ] {
        let other = mesh_of(&CORNERS, cell_type, cells);
        assert_eq!(
            unsafe { meshers_mesh_label_regions(other, field) },
            MESHERS_INVALID_ARGUMENT
        );
        assert!(last_error().contains("volume mesh"), "{}", last_error());
        unsafe { meshers_mesh_free(other) };
    }
    unsafe {
        meshers_mesh_free(mesh);
        meshers_field_free(field);
    }
}

#[test]
fn interfaces_on_a_periodic_seam_are_kept() {
    // Spheres 1 and 2 of radius r = 0.2 at x = 0.1 and x = 0.9, in the unit box
    // periodic along x. The image of sphere 1 at x = 1.1 overlaps sphere 2 by
    // d = 0.2: they meet on the seam x = 0 ~ x = 1, on a disc of area
    // pi (r d - d^2 / 4), where the cells of the two spheres have distinct nodes.
    let mut particles = null_mut();
    assert_eq!(
        unsafe { meshers_particles_create(&mut particles) },
        MESHERS_OK
    );
    let centers = [0.1, 0.5, 0.5, 0.9, 0.5, 0.5];
    let radii = [0.2; 2];
    let ids = [1u32, 2];
    let status = unsafe {
        meshers_particles_add_spheres(particles, centers.as_ptr(), radii.as_ptr(), ids.as_ptr(), 2)
    };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let (lower, upper, along_x) = ([0.; 3], [1.; 3], [1u8, 0, 0]);
    let status = unsafe {
        meshers_particles_set_periodic(particles, lower.as_ptr(), upper.as_ptr(), along_x.as_ptr())
    };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let mut field = null_mut();
    assert_eq!(
        unsafe { meshers_particles_field(particles, &mut field) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    unsafe { meshers_particles_free(particles) };

    let mut options = volume_options();
    options.cells = [20; 3];
    options.periodic = along_x;
    options.geometry_tolerance = 0.02;
    options.threads = 2;
    let mut mesh = null_mut();
    let status = unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let count = unsafe { meshers_mesh_periodic_pair_count(mesh, 0) };
    assert!(count > 0);
    let path = std::env::temp_dir().join(format!("meshers-pairs-{}.vtu", std::process::id()));
    let name = CString::new(path.to_str().unwrap()).unwrap();
    let status = unsafe { meshers_mesh_write(mesh, name.as_ptr(), MESHERS_FORMAT_AUTO) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let xml = std::fs::read_to_string(&path).unwrap();
    std::fs::remove_file(path).unwrap();
    let array = xml.split_once(r#"Name="periodic_x""#).unwrap().1;
    let data = array.split_once('>').unwrap().1.split_once('<').unwrap().0;
    let ids: Vec<u32> = data
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    // SAFETY: the live mesh owns two indices per pair until the next mutation.
    let pairs =
        unsafe { std::slice::from_raw_parts(meshers_mesh_periodic_pairs(mesh, 0), 2 * count) };
    assert_eq!(ids, pairs);
    assert!(!xml.contains("periodic_y") && !xml.contains("periodic_z"));
    assert_eq!(
        unsafe { meshers_mesh_label_regions(mesh, field) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    let arrays = view(mesh);
    assert!(arrays.regions.contains(&1) && arrays.regions.contains(&2));
    assert!(!arrays.interfaces.is_empty());
    assert!(arrays.interface_regions.iter().all(|pair| *pair == [1, 2]));
    // Each face is given by the nodes of the cell in region 1, on the face x = 0,
    // and its normal points from region 1 into region 2 across the seam: -x.
    for &face in arrays.interfaces {
        let [a, b, c] = face.map(|node| arrays.points[node as usize]);
        assert!([a, b, c].iter().all(|p| p[0].abs() < 1e-12), "{face:?}");
        let normal = meshers_core::cross(meshers_core::sub(b, a), meshers_core::sub(c, a));
        assert!(normal[0] < 0., "{face:?}");
    }
    let area: f64 = arrays
        .interfaces
        .iter()
        .map(|&triangle| triangle_area(arrays.points, triangle))
        .sum();
    let disc = PI * (0.2 * 0.2 - 0.2 * 0.2 / 4.);
    assert!(area > 0.7 * disc && area < 2. * disc, "{area} vs {disc}");
    unsafe {
        meshers_mesh_free(mesh);
        meshers_field_free(field);
    }
}

#[test]
fn sampled_shapes_are_instanced() {
    // A sphere of radius 0.3 sampled in single precision on 21 samples per axis
    // of [-0.5, 0.5], with k running fastest.
    let n = 21usize;
    let samples: Vec<f32> = (0..n * n * n)
        .map(|index| {
            let local =
                [index / (n * n), (index / n) % n, index % n].map(|i| -0.5 + 0.05 * i as f64);
            (meshers_core::norm(local) - 0.3) as f32
        })
        .collect();
    let mut grid = meshers_grid {
        struct_size: 0,
        values: null(),
        value_type: 9,
        order: 9,
        dims: [0; 3],
        origin: [9.; 3],
        spacing: [9.; 3],
    };
    unsafe { meshers_grid_init(&mut grid) };
    assert_eq!(grid.struct_size as usize, size_of::<meshers_grid>());
    assert_eq!(
        (grid.value_type, grid.order),
        (MESHERS_F64, MESHERS_GRID_K_FASTEST)
    );
    grid.value_type = MESHERS_F32;
    grid.dims = [n; 3];
    grid.origin = [-0.5; 3];
    grid.spacing = [0.05; 3];

    let mut particles = null_mut();
    assert_eq!(
        unsafe { meshers_particles_create(&mut particles) },
        MESHERS_OK
    );
    let mut shape = 9u32;
    // No samples yet.
    assert_eq!(
        unsafe { meshers_particles_add_shape(particles, &grid, &mut shape) },
        MESHERS_INVALID_ARGUMENT
    );
    grid.values = samples.as_ptr().cast();
    assert_eq!(
        unsafe { meshers_particles_add_shape(particles, &grid, &mut shape) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    assert_eq!(shape, 0);
    // A quarter turn about z, then a shift along x.
    let rotation = [0., -1., 0., 1., 0., 0., 0., 0., 1.];
    let translation = [2., 0., 0.];
    let status = unsafe {
        meshers_particles_add_instances(
            particles,
            shape,
            rotation.as_ptr(),
            translation.as_ptr(),
            null(),
            1,
        )
    };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let status = unsafe {
        meshers_particles_add_instances(
            particles,
            5,
            rotation.as_ptr(),
            translation.as_ptr(),
            null(),
            1,
        )
    };
    assert_eq!(status, MESHERS_INVALID_ARGUMENT);
    // A box with no periodic axis changes nothing; a periodic axis needs an extent.
    let (lower, upper) = ([0.; 3], [4., 0., 0.]);
    let (none, along_y) = ([0u8; 3], [0u8, 1, 0]);
    assert_eq!(
        unsafe {
            meshers_particles_set_periodic(particles, lower.as_ptr(), upper.as_ptr(), none.as_ptr())
        },
        MESHERS_OK
    );
    assert_eq!(
        unsafe {
            meshers_particles_set_periodic(
                particles,
                lower.as_ptr(),
                upper.as_ptr(),
                along_y.as_ptr(),
            )
        },
        MESHERS_INVALID_ARGUMENT
    );
    let mut field = null_mut();
    assert_eq!(
        unsafe { meshers_particles_field(particles, &mut field) },
        MESHERS_OK,
        "{}",
        last_error()
    );
    unsafe { meshers_particles_free(particles) };

    let (values, owners) = particle_set(field).nearest_batch(&[[2., 0., 0.], [2.3, 0., 0.]]);
    assert!(
        close(values[0], -0.3, 1e-6) && close(values[1], 0., 1e-6),
        "{values:?}"
    );
    // Particles are numbered in insertion order when no id is given.
    assert_eq!(owners, [0, 0]);
    unsafe { meshers_field_free(field) };
}

#[test]
fn surfaces_are_measured() {
    let mut triangles = [0u32, 2, 1, 0, 1, 3, 0, 3, 2, 1, 2, 3];
    let wrap = |triangles: &[u32]| mesh_of(&CORNERS, meshers_io::CellType::Triangle, triangles);
    let surface = wrap(&triangles);
    let shell = metrics(surface);
    assert_eq!((shell.points, shell.triangles), (4, 4));
    assert_eq!((shell.closed, shell.oriented, shell.components), (1, 1, 1));
    assert_eq!((shell.boundary_edges, shell.non_manifold_edges), (0, 0));
    assert_eq!(shell.euler_characteristic, 2);
    assert!(close(shell.volume, 1. / 6., 1e-15));
    assert!(close(shell.area, 1.5 + 3f64.sqrt() / 2., 1e-14));
    assert!(close(shell.edge_min, 1., 1e-15) && close(shell.edge_max, 2f64.sqrt(), 1e-15));
    assert!(close(shell.edge_mean, (1. + 2f64.sqrt()) / 2., 1e-14));
    // Three right triangles and one equilateral triangle.
    let right = 3f64.sqrt() / 2.;
    assert!(close(shell.quality_min, right, 1e-14) && close(shell.quality_p01, right, 1e-14));
    assert!(close(shell.quality_mean, (3. * right + 1.) / 4., 1e-14));
    unsafe { meshers_mesh_free(surface) };

    // One triangle turned over: still closed, no longer oriented.
    triangles.swap(1, 2);
    let surface = wrap(&triangles);
    let shell = metrics(surface);
    assert_eq!((shell.closed, shell.oriented), (1, 0));
    unsafe { meshers_mesh_free(surface) };
    // One triangle missing: three edges are open.
    let surface = wrap(&triangles[3..]);
    let shell = metrics(surface);
    assert_eq!((shell.closed, shell.boundary_edges), (0, 3));
    assert_eq!(shell.euler_characteristic, 1);
    unsafe { meshers_mesh_free(surface) };
}

#[test]
fn bad_arguments_are_refused_with_a_message() {
    assert_eq!(
        unsafe { meshers_particles_create(null_mut()) },
        MESHERS_INVALID_ARGUMENT
    );
    assert!(!last_error().is_empty());

    // An empty particle set has no field.
    let mut particles = null_mut();
    assert_eq!(
        unsafe { meshers_particles_create(&mut particles) },
        MESHERS_OK
    );
    let mut field = null_mut();
    assert_eq!(
        unsafe { meshers_particles_field(particles, &mut field) },
        MESHERS_INVALID_ARGUMENT
    );
    assert!(field.is_null());
    unsafe { meshers_particles_free(particles) };

    let ball = Ball::new([0.5; 3], 0.3);
    let field = callback_field(&ball, true, true);
    let mut options = volume_options();
    let mut mesh = null_mut();
    assert_eq!(
        unsafe { meshers_generate_volume(null(), null(), &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    assert!(last_error().contains("field"), "{}", last_error());
    assert_eq!(
        unsafe { meshers_generate_volume(field, null(), null(), &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    assert_eq!(
        unsafe { meshers_generate_volume(field, null(), &options, null_mut()) },
        MESHERS_INVALID_ARGUMENT
    );
    options.phase = 9;
    assert_eq!(
        unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    options.phase = MESHERS_PHASE_INSIDE;
    options.order = 3;
    assert_eq!(
        unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    options.order = 1;
    options.bounds_max = options.bounds_min;
    assert_eq!(
        unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    // A size field is for adaptation.
    let mut options = volume_options();
    assert_eq!(
        unsafe { meshers_generate_volume(field, field, &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    options.cells = [3; 3];
    assert_eq!(
        unsafe { meshers_generate_volume(field, null(), &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    assert!(mesh.is_null());
    // An optional handle is checked like a required one.
    let shifted = field.cast::<u8>().wrapping_add(1).cast::<meshers_field>();
    assert_eq!(
        unsafe { meshers_generate_volume(field, shifted, &volume_options(), &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    assert!(
        last_error().contains("size is misaligned"),
        "{}",
        last_error()
    );
    assert!(mesh.is_null());

    // Regions come from a particle field, on a volume mesh.
    let volume = mesh_of(&CORNERS, meshers_io::CellType::Tet4, &[0, 1, 2, 3]);
    assert_eq!(
        unsafe { meshers_mesh_label_regions(volume, field) },
        MESHERS_INVALID_ARGUMENT
    );
    assert_eq!(
        unsafe { meshers_mesh_label_regions(volume, null()) },
        MESHERS_INVALID_ARGUMENT
    );
    assert_eq!(
        unsafe { meshers_mesh_diagnostics(volume, null_mut()) },
        MESHERS_INVALID_ARGUMENT
    );
    assert_eq!(
        unsafe { meshers_mesh_write(volume, null(), MESHERS_FORMAT_VTU) },
        MESHERS_INVALID_ARGUMENT
    );
    // The accessors read nothing through a misaligned mesh.
    let shifted = volume.cast::<u8>().wrapping_add(1).cast::<meshers_mesh>();
    unsafe {
        assert_eq!(meshers_mesh_point_count(volume), 4);
        assert_eq!(meshers_mesh_point_count(shifted), 0);
        assert!(meshers_mesh_points(shifted).is_null());
        meshers_mesh_free(volume);
    }

    // NULL objects: nothing to free, nothing to read.
    unsafe {
        meshers_field_free(null_mut());
        meshers_particles_free(null_mut());
        meshers_mesh_free(null_mut());
        meshers_callback_field_init(null_mut());
        meshers_volume_options_init(null_mut());
        meshers_surface_options_init(null_mut());
        meshers_grid_init(null_mut());
        assert_eq!(meshers_mesh_point_count(null()), 0);
        assert_eq!(meshers_mesh_cell_count(null()), 0);
        assert_eq!(meshers_mesh_cell_type(null()), 0);
        assert!(meshers_mesh_points(null()).is_null());
        assert!(meshers_mesh_cells(null()).is_null());
        assert!(meshers_mesh_cell_regions(null()).is_null());
        assert_eq!(meshers_mesh_boundary_count(null()), 0);
        assert_eq!(meshers_mesh_interface_count(null()), 0);
        meshers_field_free(field);
    }
}

#[cfg(feature = "surface")]
#[test]
fn a_sphere_surface_is_extracted_and_remeshed() {
    let radius = 0.35;
    let ball = Ball::new([0.; 3], radius);
    let field = callback_field(&ball, true, true);
    let mut options = meshers_surface_options::defaults();
    options.struct_size = 0;
    unsafe { meshers_surface_options_init(&mut options) };
    assert_eq!(
        options.struct_size as usize,
        size_of::<meshers_surface_options>()
    );
    // The box is required here.
    let mut mesh = null_mut();
    assert_eq!(
        unsafe { meshers_generate_surface(field, null(), &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    options.bounds_min = [-0.5; 3];
    options.bounds_max = [0.5; 3];
    options.cells = 24;
    // Equal bounds on the length ask for a uniform mesh.
    let length = 0.07;
    options.tolerance = 0.01;
    options.min_length = length;
    options.max_length = length;
    let status = unsafe { meshers_generate_surface(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    assert_eq!(unsafe { meshers_mesh_cell_type(mesh) }, MESHERS_TRIANGLE);
    let arrays = view(mesh);
    assert_eq!(arrays.regions.len(), arrays.cells.len() / 3);
    assert!(arrays.regions.iter().all(|&tag| tag == MESHERS_TAG_WALL));
    assert!(arrays.boundary.is_empty());
    let shell = metrics(mesh);
    assert_eq!((shell.closed, shell.oriented, shell.components), (1, 1, 1));
    assert_eq!(shell.euler_characteristic, 2);
    let exact = 4. / 3. * PI * radius * radius * radius;
    assert!(
        close(shell.volume, exact, 0.03 * exact),
        "{} vs {exact}",
        shell.volume
    );
    assert!(
        shell.edge_mean > 0.85 * length && shell.edge_mean < 1.2 * length,
        "{}",
        shell.edge_mean
    );
    let report = diagnostics(mesh);
    assert!(report.maximum_surface_error <= 0.01);
    assert!(close(report.volume, shell.volume, 1e-9));
    let uniform = shell.triangles;
    unsafe { meshers_mesh_free(mesh) };

    // A size field without remeshing has nothing to act on.
    options.remesh = 0;
    assert_eq!(
        unsafe { meshers_generate_surface(field, field, &options, &mut mesh) },
        MESHERS_INVALID_ARGUMENT
    );
    // The extraction alone, with the box cutting the ball at z = 0.2.
    options.bounds_max = [0.5, 0.5, 0.2];
    let status = unsafe { meshers_generate_surface(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let cut = view(mesh);
    assert!(cut.regions.contains(&MESHERS_TAG_WALL) && cut.regions.contains(&MESHERS_TAG_ZMAX));
    assert!(
        cut.regions
            .iter()
            .all(|&tag| tag == MESHERS_TAG_WALL || tag == MESHERS_TAG_ZMAX)
    );
    assert_eq!(metrics(mesh).closed, 1);
    unsafe { meshers_mesh_free(mesh) };

    // The extraction of the whole ball, remeshed through its signed distance in
    // its own bounding box.
    options.bounds_max = [0.5; 3];
    let status = unsafe { meshers_generate_surface(field, null(), &options, &mut mesh) };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let extracted = view(mesh);
    let before = metrics(mesh);
    assert_ne!(before.triangles, uniform);
    let mut remeshing = meshers_surface_options::defaults();
    remeshing.cells = 24;
    remeshing.threads = 2;
    remeshing.tolerance = 0.03;
    remeshing.min_length = 0.04;
    remeshing.max_length = 0.12;
    let mut remeshed = null_mut();
    let status = unsafe {
        meshers_remesh_surface(
            extracted.points.as_ptr().cast(),
            extracted.points.len(),
            extracted.cells.as_ptr(),
            extracted.cells.len() / 3,
            null(),
            &remeshing,
            &mut remeshed,
        )
    };
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let after = metrics(remeshed);
    assert_eq!((after.closed, after.oriented, after.components), (1, 1, 1));
    assert!(
        close(after.volume, before.volume, 0.05 * before.volume),
        "{} vs {}",
        after.volume,
        before.volume
    );
    // The enlarged box does not touch the surface.
    assert!(
        view(remeshed)
            .regions
            .iter()
            .all(|&tag| tag == MESHERS_TAG_WALL)
    );
    unsafe {
        meshers_mesh_free(remeshed);
        meshers_mesh_free(mesh);
        meshers_field_free(field);
    }
}

#[cfg(feature = "surface")]
#[test]
fn an_inward_surface_is_not_remeshed() {
    // The unit cube, corner x + 2 y + 4 z, triangles counter-clockwise seen from
    // outside: signed volume 1.
    let points: Vec<[f64; 3]> = (0..8)
        .map(|corner| [corner & 1, (corner >> 1) & 1, corner >> 2].map(f64::from))
        .collect();
    let outward: [[u32; 3]; 12] = [
        [0, 2, 3],
        [0, 3, 1],
        [4, 5, 7],
        [4, 7, 6],
        [0, 1, 5],
        [0, 5, 4],
        [2, 6, 7],
        [2, 7, 3],
        [0, 4, 6],
        [0, 6, 2],
        [1, 3, 7],
        [1, 7, 5],
    ];
    let inward = outward.map(|[a, b, c]| [a, c, b]);
    let mut options = meshers_surface_options::defaults();
    options.cells = 16;
    options.threads = 2;
    options.tolerance = 0.05;
    options.min_length = 0.1;
    options.max_length = 0.3;
    let remesh = |triangles: &[[u32; 3]], mesh: &mut *mut meshers_mesh| unsafe {
        meshers_remesh_surface(
            points.as_ptr().cast(),
            points.len(),
            triangles.as_ptr().cast(),
            triangles.len(),
            null(),
            &options,
            mesh,
        )
    };
    let mut mesh = null_mut();
    assert_eq!(remesh(&outward, &mut mesh), MESHERS_OK, "{}", last_error());
    let volume = metrics(mesh).volume;
    assert!(close(volume, 1., 0.1), "{volume}");
    unsafe { meshers_mesh_free(mesh) };

    let mut mesh = null_mut();
    assert_eq!(remesh(&inward, &mut mesh), MESHERS_INVALID_ARGUMENT);
    assert!(last_error().contains("face outward"), "{}", last_error());
    assert!(mesh.is_null());
}

#[cfg(not(feature = "surface"))]
#[test]
fn surface_functions_are_absent_from_this_build() {
    let ball = Ball::new([0.; 3], 0.35);
    let field = callback_field(&ball, true, true);
    let options = meshers_surface_options::defaults();
    let mut mesh = std::ptr::dangling_mut();
    assert_eq!(meshers_has_surface_meshing(), 0);
    assert_eq!(
        unsafe { meshers_generate_surface(field, null(), &options, &mut mesh) },
        MESHERS_UNSUPPORTED
    );
    assert!(mesh.is_null());
    let (points, triangles) = ([0.; 3], [0u32; 3]);
    assert_eq!(
        unsafe {
            meshers_remesh_surface(
                points.as_ptr(),
                1,
                triangles.as_ptr(),
                1,
                null(),
                &options,
                &mut mesh,
            )
        },
        MESHERS_UNSUPPORTED
    );
    unsafe { meshers_field_free(field) };
}

/// The unit cube, corner x + 2 y + 4 z, two outward triangles per face and one
/// patch tag per face.
fn tagged_cube() -> (Vec<[f64; 3]>, Vec<[u32; 3]>, Vec<u32>) {
    let points = (0..8)
        .map(|corner| [corner & 1, (corner >> 1) & 1, corner >> 2].map(f64::from))
        .collect();
    let triangles = vec![
        [0, 2, 3],
        [0, 3, 1],
        [4, 5, 7],
        [4, 7, 6],
        [0, 1, 5],
        [0, 5, 4],
        [2, 6, 7],
        [2, 7, 3],
        [0, 4, 6],
        [0, 6, 2],
        [1, 3, 7],
        [1, 7, 5],
    ];
    let patches = (0..12).map(|t| 100 + t / 2).collect();
    (points, triangles, patches)
}

#[test]
fn patches_keep_their_edges_and_tags() {
    let (points, triangles, patches) = tagged_cube();
    let mut options = meshers_surface_options::defaults();
    options.max_length = 0.1;
    options.min_length = 0.1;
    let remesh = |patches: *const u32, options: &meshers_surface_options| {
        let mut mesh = null_mut();
        let status = unsafe {
            meshers_remesh_patches(
                points.as_ptr().cast(),
                points.len(),
                triangles.as_ptr().cast(),
                triangles.len(),
                patches,
                options,
                &mut mesh,
            )
        };
        (status, mesh)
    };
    let (status, mesh) = remesh(patches.as_ptr(), &options);
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    let result = view(mesh);
    // Every face of the cube keeps its area under its own tag, so no triangle
    // crosses an edge of the cube.
    let mut areas = std::collections::BTreeMap::new();
    for (t, &tag) in result.cells.chunks(3).zip(result.regions) {
        let [a, b, c] = [t[0], t[1], t[2]].map(|v| result.points[v as usize]);
        let (u, w) = (
            [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
            [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
        );
        let n = [
            u[1] * w[2] - u[2] * w[1],
            u[2] * w[0] - u[0] * w[2],
            u[0] * w[1] - u[1] * w[0],
        ];
        *areas.entry(tag).or_insert(0.) += 0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    }
    assert_eq!(
        areas.keys().copied().collect::<Vec<_>>(),
        (100..106).collect::<Vec<_>>()
    );
    assert!(
        areas.values().all(|&area| close(area, 1., 1e-12)),
        "{areas:?}"
    );
    let d = diagnostics(mesh);
    assert!(close(d.volume, 1., 1e-12));
    assert!(d.maximum_surface_error < 1e-12 && d.maximum_coverage_error < 1e-12);
    assert!(d.minimum_quality > 0.4);
    let m = metrics(mesh);
    assert_eq!((m.closed, m.oriented, m.components), (1, 1, 1));
    unsafe { meshers_mesh_free(mesh) };

    // Without tags the cube is one patch; a feature angle finds its edges again.
    options.feature_angle = 30.;
    let (status, mesh) = remesh(null(), &options);
    assert_eq!(status, MESHERS_OK, "{}", last_error());
    assert!(view(mesh).regions.iter().all(|&tag| tag == 0));
    assert!(diagnostics(mesh).maximum_coverage_error < 1e-12);
    unsafe { meshers_mesh_free(mesh) };

    options.max_length = 0.;
    assert_eq!(
        remesh(patches.as_ptr(), &options).0,
        MESHERS_INVALID_ARGUMENT
    );
    options.max_length = 0.1;
    options.feature_angle = -1.;
    assert_eq!(
        remesh(patches.as_ptr(), &options).0,
        MESHERS_INVALID_ARGUMENT
    );
}
