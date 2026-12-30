use meshers_core::{
    Point,
    implicit::{self, Options, Region, ScalarField},
};
use std::sync::atomic::{AtomicUsize, Ordering};

struct Field {
    batch: bool,
    largest: AtomicUsize,
}
impl ScalarField for Field {
    fn value(&self, p: Point) -> f64 {
        meshers_core::field(p)
    }
    fn prefers_batches(&self) -> bool {
        self.batch
    }
    fn values(&self, p: &[Point]) -> Vec<f64> {
        self.largest.fetch_max(p.len(), Ordering::Relaxed);
        p.iter().map(|&p| self.value(p)).collect()
    }
}

#[test]
fn batched_optimizer_preserves_scalar_mesh() {
    for threads in [0, 1, 4] {
        let options = Options {
            cells: [8; 3],
            region: Region::Band {
                lower: -0.5,
                upper: 0.5,
            },
            periodic: [true; 3],
            geometry_tolerance: 0.1,
            optimize_passes: 1,
            threads,
            ..Options::default()
        };
        let a = Field {
            batch: false,
            largest: AtomicUsize::new(0),
        };
        let b = Field {
            batch: true,
            largest: AtomicUsize::new(0),
        };
        let old = implicit::generate(&a, options).unwrap();
        let new = implicit::generate(&b, options).unwrap();
        assert_eq!(
            old.mesh.points, new.mesh.points,
            "coordinates threads={threads}"
        );
        assert_eq!(old.mesh.tets, new.mesh.tets);
        assert_eq!(old.mesh.surface, new.mesh.surface);
        assert_eq!(old.periodic_pairs, new.periodic_pairs);
        assert_eq!(
            old.diagnostics.maximum_sampled_surface_error,
            new.diagnostics.maximum_sampled_surface_error
        );
        assert!(b.largest.load(Ordering::Relaxed) > 8);
    }
}

struct Sphere(bool);
impl ScalarField for Sphere {
    fn value(&self, p: Point) -> f64 {
        ((p[0] - 0.47).powi(2) + (p[1] - 0.51).powi(2) + (p[2] - 0.49).powi(2)).sqrt() - 0.29
    }
    fn prefers_batches(&self) -> bool {
        self.0
    }
}
#[test]
fn nonperiodic_sphere_batches_preserve_mesh() {
    for (threads, minimum_quality) in [(0, 0.), (1, 0.), (1, 0.1)] {
        let options = Options {
            cells: [10; 3],
            minimum_quality,
            geometry_tolerance: 0.03,
            optimize_passes: 2,
            threads,
            ..Options::default()
        };
        let a = implicit::generate(&Sphere(false), options).unwrap();
        let b = implicit::generate(&Sphere(true), options).unwrap();
        assert_eq!(a.mesh.points, b.mesh.points);
        assert_eq!(a.mesh.tets, b.mesh.tets);
        assert_eq!(a.mesh.surface, b.mesh.surface);
        assert_eq!(
            a.diagnostics.maximum_sampled_surface_error,
            b.diagnostics.maximum_sampled_surface_error
        );
    }
}

struct ConstantNegative(bool);
impl ScalarField for ConstantNegative {
    fn value(&self, _p: Point) -> f64 {
        -1.0
    }
    fn prefers_batches(&self) -> bool {
        self.0
    }
    fn values(&self, p: &[Point]) -> Vec<f64> {
        vec![-1.0; p.len()]
    }
}

#[test]
fn constant_negative_cube_preserves_origin_and_connectivity() {
    let options = Options {
        cells: [4; 3],
        periodic: [false; 3],
        snap: 0.0,
        optimize_passes: 0,
        ..Options::default()
    };
    let scalar = implicit::generate(&ConstantNegative(false), options).unwrap();
    let batched = implicit::generate(&ConstantNegative(true), options).unwrap();
    assert_eq!(scalar.mesh.tets.len(), 768);
    assert_eq!(scalar.mesh.points[0], [0.0, 0.0, 0.0]);
    assert_eq!(scalar.mesh.points, batched.mesh.points);
    assert_eq!(scalar.mesh.tets, batched.mesh.tets);
    assert_eq!(scalar.mesh.surface, batched.mesh.surface);
}

#[test]
fn batched_clipping_enforces_max_tetrahedra_during_traversal() {
    let options = Options {
        cells: [32; 3],
        periodic: [false; 3],
        snap: 0.0,
        optimize_passes: 0,
        max_tetrahedra: 1,
        ..Options::default()
    };
    let err = match implicit::generate(&ConstantNegative(true), options) {
        Ok(_) => panic!("expected tetrahedron budget error"),
        Err(e) => e.to_string(),
    };
    assert!(
        err.contains("tetrahedron budget exhausted"),
        "unexpected error: {err}"
    );
}

struct ObliquePlane(bool);
impl ScalarField for ObliquePlane {
    fn value(&self, p: Point) -> f64 {
        p[0] + 0.21 * p[1] - 0.17 * p[2] - 0.56
    }
    fn prefers_batches(&self) -> bool {
        self.0
    }
    fn values(&self, pts: &[Point]) -> Vec<f64> {
        pts.iter().map(|&p| self.value(p)).collect()
    }
}

#[test]
fn oblique_plane_batches_preserve_exact_node_and_tet_numbering() {
    let options = Options {
        cells: [12; 3],
        periodic: [false; 3],
        snap: 0.0,
        optimize_passes: 0,
        geometry_tolerance: 0.1,
        threads: 1,
        ..Options::default()
    };
    let scalar = implicit::generate(&ObliquePlane(false), options).unwrap();
    let batched = implicit::generate(&ObliquePlane(true), options).unwrap();
    assert_eq!(scalar.mesh.tets.len(), 13_909);
    assert_eq!(scalar.mesh.points, batched.mesh.points);
    assert_eq!(scalar.mesh.tets, batched.mesh.tets);
    assert_eq!(scalar.mesh.surface, batched.mesh.surface);
}

#[test]
fn sampling_uses_the_worker_budget_without_optimization() {
    struct Probe(AtomicUsize);
    impl ScalarField for Probe {
        fn value(&self, p: Point) -> f64 {
            p[0] - 0.41
        }
        fn values(&self, points: &[Point]) -> Vec<f64> {
            if rayon::current_thread_index().is_some() {
                self.0
                    .fetch_max(rayon::current_num_threads(), Ordering::Relaxed);
            }
            points.iter().map(|&p| self.value(p)).collect()
        }
    }
    let opts = Options {
        cells: [12; 3],
        optimize_passes: 0,
        geometry_tolerance: 0.1,
        ..Options::default()
    };
    assert_eq!(opts.threads, meshers_core::AUTO_THREADS);
    let probe = Probe(AtomicUsize::new(0));
    let serial = implicit::generate(&probe, Options { threads: 1, ..opts }).unwrap();
    assert_eq!(probe.0.load(Ordering::Relaxed), 0);
    for (threads, expected) in [
        (2, 2),
        (
            meshers_core::AUTO_THREADS,
            meshers_core::automatic_threads(opts.cells),
        ),
    ] {
        probe.0.store(0, Ordering::Relaxed);
        let parallel = implicit::generate(&probe, Options { threads, ..opts }).unwrap();
        assert_eq!(
            probe.0.load(Ordering::Relaxed),
            if expected > 1 { expected } else { 0 }
        );
        assert_eq!(parallel.mesh.points, serial.mesh.points);
        assert_eq!(parallel.mesh.tets, serial.mesh.tets);
        assert_eq!(parallel.mesh.surface, serial.mesh.surface);
        assert_eq!(parallel.boundary_tags, serial.boundary_tags);
    }
}

#[test]
fn automatic_workers_respect_caller_and_grid_limits() {
    let count = meshers_core::available_threads();
    assert_eq!(meshers_core::automatic_threads([4; 3]), count.min(2));
    assert_eq!(meshers_core::automatic_threads([128; 3]), count);
    rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap()
        .install(|| {
            assert_eq!(meshers_core::automatic_threads([128; 3]), count.min(2));
        });
}
