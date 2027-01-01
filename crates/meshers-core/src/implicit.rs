//! CPU meshing of bounded scalar fields. Geometry is evaluated in physical coordinates.
//! Sampling is not a proof that arbitrarily small components have been found.
mod cell_sizes;
pub mod intersection;
mod seeded;
pub use cell_sizes::CellSizeField;
pub use seeded::{adapt_intersection, adapt_intersection_with_size};

use crate::error::TrialError;
use crate::geometry::wall_distance;
use crate::{Mesh, MeshingError, Point, determinant, dot, geometry::Geometry, norm, quality, sub};
use foldhash::{HashMap as FastMap, HashSet as FastSet};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, VecDeque};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

/// Fast MMG-normalized quality `quality(p).powf(1.5)` using a precomputed
/// determinant, avoiding two fractional `powf` calls in hot loops.
#[inline]
fn mmg_from_det(p: [Point; 4], det: f64) -> f64 {
    if det <= 0. {
        return 0.;
    }
    let e01 = sub(p[0], p[1]);
    let e02 = sub(p[0], p[2]);
    let e03 = sub(p[0], p[3]);
    let e12 = sub(p[1], p[2]);
    let e13 = sub(p[1], p[3]);
    let e23 = sub(p[2], p[3]);
    let s = dot(e01, e01)
        + dot(e02, e02)
        + dot(e03, e03)
        + dot(e12, e12)
        + dot(e13, e13)
        + dot(e23, e23);
    const TWELVE_SQRT_THREE: f64 = 20.784_609_690_826_528;
    let q = TWELVE_SQRT_THREE * det / (s * s.sqrt());
    if q.is_finite() && q > 0. {
        q
    } else {
        quality(p).powf(1.5)
    }
}

/// A deterministic spatial function. Values and optional gradients must be finite.
/// The function must be defined in a small neighborhood of the box for numerical derivatives.
pub trait ScalarField: Sync {
    fn value(&self, point: Point) -> f64;
    /// Optional global upper bound on the change in field value per unit
    /// distance. The gap search uses it to exclude edges without a crossing.
    fn lipschitz_bound(&self) -> Option<f64> {
        None
    }
    /// Optional upper bound on `|f(p + t * delta) - ((1 - t) f(p) + t f(p + delta))|`
    /// for `t in [0, 1]`, in raw field units (e.g. `max |f''| / 8`).
    fn edge_deviation_bound(&self, _delta: Point) -> Option<f64> {
        None
    }
    /// Prefer bounded vector evaluation in optimization. Scalar implementations keep their path.
    fn prefers_batches(&self) -> bool {
        false
    }
    /// Allow concurrent calls on disjoint sample ranges. Vector callbacks and
    /// device adapters can keep entire batches on the calling thread.
    fn parallel_batches(&self) -> bool {
        !self.prefers_batches()
    }
    fn gradients(&self, points: &[Point]) -> Vec<Option<Point>> {
        points.iter().map(|&p| self.gradient(p)).collect()
    }
    fn values(&self, points: &[Point]) -> Vec<f64> {
        points.iter().map(|&p| self.value(p)).collect()
    }
    /// Cooperative interruption hook for language bindings or application cancellation.
    fn check(&self) -> Result<(), String> {
        Ok(())
    }
    fn gradient(&self, _point: Point) -> Option<Point> {
        None
    }
    fn value_and_gradient(&self, point: Point) -> (f64, Option<Point>) {
        (self.value(point), self.gradient(point))
    }
    fn values_and_gradients(&self, points: &[Point]) -> (Vec<f64>, Vec<Option<Point>>) {
        (self.values(points), self.gradients(points))
    }
}
impl<F: Fn(Point) -> f64 + Sync> ScalarField for F {
    fn value(&self, point: Point) -> f64 {
        self(point)
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Region {
    /// The negative sublevel set of the supplied function.
    Negative,
    /// A constant interval in raw field units. Width is upper minus lower.
    Band { lower: f64, upper: f64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Minimum and maximum corners in physical coordinates.
    pub bounds: [Point; 2],
    pub cells: [usize; 3],
    pub region: Region,
    /// Explicit translational constraints, one per box axis. Default: none.
    pub periodic: [bool; 3],
    /// Maximum sampled implicit-boundary distance estimate in physical units.
    pub geometry_tolerance: f64,
    /// Required minimum MMG element quality in `[0,1]`. Zero disables the quality gate.
    pub minimum_quality: f64,
    pub max_tetrahedra: usize,
    pub optimize_passes: usize,
    /// Optional length-ranked interior bisection after optimization. Zero disables it.
    pub interior_refine_nodes: usize,
    /// Maximum constrained lattice snap displacement as a fraction of the smallest cell spacing.
    pub snap: f64,
    /// CPU limit. Defaults to [`crate::AUTO_THREADS`]. Use 1 for one worker or 0 for legacy serial ordering.
    pub threads: usize,
    /// Size-driven adaptation with exact boundary projection instead of fixed
    /// surface refinement. `None` keeps the lattice pipeline.
    pub adapt: Option<crate::tet_adapt::Options>,
    /// Element order: 1 (linear) or 2 (10-node, wall edges curved onto the field).
    pub order: u8,
    /// Experimental local fitting of quadratic wall faces. Requires order two.
    pub curved_fit: bool,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            bounds: [[0.; 3], [1.; 3]],
            cells: [24; 3],
            region: Region::Negative,
            periodic: [false; 3],
            geometry_tolerance: 0.01,
            minimum_quality: 0.,
            max_tetrahedra: 2_000_000,
            optimize_passes: 4,
            interior_refine_nodes: 0,
            snap: 0.2,
            threads: crate::AUTO_THREADS,
            adapt: None,
            order: 1,
            curved_fit: false,
        }
    }
}

#[derive(Debug)]
pub struct Diagnostics {
    pub retained_constraints: usize,
    pub polyhedral_constraints: usize,
    pub polyhedral_regions: usize,
    pub empty: bool,
    /// Signed volume of the returned geometry, integrating curved Tet10 mappings.
    pub volume: f64,
    /// MMG quality of the four corner nodes, including for quadratic output.
    pub minimum_mmg_quality: f64,
    pub elements_below_quality_01: usize,
    pub reverted_snap_vertices: usize,
    /// Last-resort defeaturing: wall vertices merged or moved off the wall to
    /// reach `minimum_quality`. Nonzero means the geometry changed there,
    /// within `geometry_tolerance`.
    pub defeaturing_moves: usize,
    /// Elements removed after clipping because their centroid lay outside the
    /// solid by more than `geometry_tolerance`: they bridged a gap narrower
    /// than a cell.
    pub removed_bridging_elements: usize,
    /// Lattice edges split before clipping because they hid two walls closer
    /// than a cell.
    pub refined_lattice_edges: usize,
    /// Wall vertices moved off the wall, within half the geometry tolerance,
    /// so that the flat facets enclose the volume of the curved solid.
    pub balanced_wall_vertices: usize,
    /// Elements below an MMG quality of 0.2 that local remeshing lifted
    /// above it, without moving the wall.
    pub improved_elements: usize,
    /// The final checks refused the adapted mesh and the uniform lattice
    /// mesh of the same field was returned instead.
    pub adaptation_abandoned: bool,
    pub inserted_interior_nodes: usize,
    pub maximum_sampled_surface_error: f64,
    /// Largest sampled distance from the wall of the solid to the meshed
    /// wall, the direction `maximum_sampled_surface_error` cannot see: a
    /// feature the mesh lost or smoothed has no facet to report it. Sampled
    /// where lines finer than the lattice cross the wall, and capped at the
    /// search reach. Zero when not measured.
    pub maximum_sampled_coverage_error: f64,
    pub adapt: Option<crate::tet_adapt::Stats>,
}
pub struct QuadraticOutput {
    pub elements: crate::quadratic::Quadratic,
    pub periodic_pairs: [Vec<[usize; 2]>; 3],
}
pub struct Output {
    /// Linear mesh; with `order: 2` its points are the vertices of `quadratic`.
    pub quadratic: Option<QuadraticOutput>,
    pub mesh: Mesh,
    /// One tag per boundary triangle: 0 implicit, 1/2 x-/x+, 3/4 y-/y+, 5/6 z-/z+.
    pub boundary_tags: Vec<u8>,
    /// Opposite node indices per requested axis. Translations are box side lengths.
    pub periodic_pairs: [Vec<[usize; 2]>; 3],
    pub diagnostics: Diagnostics,
}

/// Unstable diagnostic view of supplied-background snapping, before clipping.
/// Arrays are borrowed for this callback only; no mesh admission is implied.
#[cfg(feature = "experimental-quads")]
pub struct BackgroundSnapObservation<'a> {
    pub topology_attempt: usize,
    pub validity_round: usize,
    pub points: &'a [Point],
    pub values: &'a [f64],
    pub original_values: &'a [f64],
    pub bad_tetrahedra: &'a [usize],
    pub restored_vertices: &'a [usize],
    pub threshold: f64,
}

/// Unstable borrowed diagnostics for the experimental supplied-background path.
/// Linear snapshots precede admission and may belong to a rejected result.
#[cfg(feature = "experimental-quads")]
pub enum BackgroundObservation<'a> {
    Snap(BackgroundSnapObservation<'a>),
    Linear { stage: &'static str, mesh: &'a Mesh },
}

/// Borrowed scalar-stage callback; snapshots do not imply mesh admission.
#[cfg(feature = "experimental-quads")]
pub type LinearObserver<'a> = dyn Fn(&'static str, &Mesh) + Sync + 'a;

#[derive(Clone, Copy)]
struct Background<'a> {
    points: &'a [Point],
    tetrahedra: &'a [crate::Tet],
    #[cfg(feature = "experimental-quads")]
    observer: Option<&'a (dyn Fn(BackgroundObservation<'_>) + Sync)>,
}

struct Context<'a, F: ScalarField> {
    workers: &'a crate::workers::Workers,
    field: &'a F,
    constraints: Option<&'a [&'a dyn ScalarField]>,
    halfspaces: Option<&'a [[f64; 4]]>,
    halfspace_regions: Option<&'a [intersection::ConstraintMask]>,
    size_field: Option<&'a dyn ScalarField>,
    background: Option<Background<'a>>,
    #[cfg(feature = "experimental-quads")]
    linear_observer: Option<&'a LinearObserver<'a>>,
    options: Options,
    center: f64,
    scale: f64,
    optimizer_length: f64,
    invalid: AtomicBool,
    /// The lattice was refined where an edge hid a wall crossing, so no
    /// element of its cut bridges a gap narrower than a cell.
    gaps_resolved: bool,
}
impl<F: ScalarField> Context<'_, F> {
    fn optional_trial<T>(&self, trial: Result<T, TrialError>) -> Result<Option<T>, String> {
        if self.invalid.load(Ordering::Relaxed) {
            return Err("field or gradient returned nonfinite values".into());
        }
        match trial {
            Ok(value) => Ok(Some(value)),
            Err(TrialError::Rejected(_)) => Ok(None),
            Err(TrialError::Failed(error)) => Err(error),
        }
    }
    /// The same field and box, meshed on the uniform lattice path.
    fn without_adaptation(&self) -> Self {
        Self {
            workers: self.workers,
            field: self.field,
            constraints: self.constraints,
            halfspaces: self.halfspaces,
            halfspace_regions: self.halfspace_regions,
            size_field: None,
            background: self.background,
            #[cfg(feature = "experimental-quads")]
            linear_observer: self.linear_observer,
            options: Options {
                adapt: None,
                ..self.options
            },
            center: self.center,
            scale: self.scale,
            optimizer_length: self.optimizer_length,
            invalid: AtomicBool::new(false),
            gaps_resolved: self.gaps_resolved,
        }
    }
    fn canonical(&self, mut p: Point) -> Point {
        for (a, x) in p.iter_mut().enumerate() {
            if self.options.periodic[a] && *x == self.options.bounds[1][a] {
                *x = self.options.bounds[0][a];
            }
        }
        p
    }
    /// Exact identity on the original lattice, including opposite periodic faces.
    fn lattice_key(&self, p: Point) -> [u64; 3] {
        self.canonical(p)
            .map(|x| if x == 0. { 0 } else { x.to_bits() })
    }
    fn checked(&self, value: f64) -> f64 {
        if value.is_finite() {
            value
        } else {
            self.invalid.store(true, Ordering::Relaxed);
            0.
        }
    }
    fn threshold(&self) -> f64 {
        match self.options.region {
            Region::Negative => 0.,
            Region::Band { lower, upper } => (upper - lower) / 2. / self.scale,
        }
    }
}

impl<F: ScalarField> Geometry for Context<'_, F> {
    fn constraints(&self) -> Option<&[&dyn ScalarField]> {
        self.constraints
    }
    fn halfspaces(&self) -> Option<&[[f64; 4]]> {
        self.halfspaces
    }
    fn halfspace_regions(&self) -> Option<&[intersection::ConstraintMask]> {
        self.halfspace_regions
    }
    fn optimizer_length(&self) -> f64 {
        self.optimizer_length
    }
    fn minimum_quality(&self) -> f64 {
        self.options.minimum_quality
    }
    fn refinement_quality_floor(&self) -> f64 {
        // Experimental: allow curvature refinement down to the requested
        // FEA shape gate, retaining the historical ceiling for higher targets.
        if self.options.minimum_quality > 0. {
            self.options.minimum_quality.clamp(0.1, 0.25)
        } else {
            0.25
        }
    }
    fn geometry_tolerance(&self) -> Option<f64> {
        Some(WORKING_TOLERANCE * self.options.geometry_tolerance)
    }
    fn periodic(&self) -> [bool; 3] {
        self.options.periodic
    }
    fn holds_samples(&self) -> bool {
        self.options.adapt.is_some()
    }
    fn batched(&self) -> bool {
        self.field.prefers_batches()
    }
    fn target_lengths(&self, points: &[Point]) -> Option<Vec<f64>> {
        self.size_field.map(|field| {
            let canonical: Vec<_> = points.iter().map(|&point| self.canonical(point)).collect();
            self.workers.values(field, &canonical)
        })
    }
    fn values(&self, points: &[Point]) -> Vec<f64> {
        let canonical: Vec<_> = points.iter().map(|&p| self.canonical(p)).collect();
        let values = self.workers.values(self.field, &canonical);
        if values.len() != points.len() {
            self.invalid.store(true, Ordering::Relaxed);
            return vec![0.; points.len()];
        }
        values
            .into_iter()
            .map(|v| self.checked((v - self.center) / self.scale))
            .collect()
    }
    fn gradients(&self, points: &[Point]) -> Vec<Point> {
        // Equal periodic traces can meet with different physical normal derivatives.
        // Keep the closed-cell side when evaluating normals, including exact caps.
        let gradients = self.workers.gradients(self.field, points);
        if gradients.len() != points.len() {
            self.invalid.store(true, Ordering::Relaxed);
            return vec![[0.; 3]; points.len()];
        }
        gradients
            .into_iter()
            .zip(points)
            .map(|(g, &p)| {
                g.map_or_else(
                    || self.gradient(p),
                    |g| g.map(|v| self.checked(v / self.scale)),
                )
            })
            .collect()
    }
    fn value_and_gradient(&self, p: Point) -> (f64, Point) {
        let canonical = self.canonical(p);
        if canonical == p {
            let (v, g) = self.field.value_and_gradient(p);
            let value = self.checked((v - self.center) / self.scale);
            let grad = g.map_or_else(
                || self.gradient(p),
                |g| g.map(|x| self.checked(x / self.scale)),
            );
            (value, grad)
        } else {
            (self.value(p), self.gradient(p))
        }
    }
    fn values_and_gradients(&self, points: &[Point]) -> (Vec<f64>, Vec<Point>) {
        // Evaluate the full batch through the fused worker path for physical-side
        // gradients and values, then overwrite only the few values whose periodic
        // canonical point differs from their physical point.
        let (raw_values, raw_grads) = self.workers.values_and_gradients(self.field, points);
        if raw_values.len() != points.len() || raw_grads.len() != points.len() {
            self.invalid.store(true, Ordering::Relaxed);
            return (vec![0.; points.len()], vec![[0.; 3]; points.len()]);
        }
        let mut values: Vec<f64> = raw_values
            .into_iter()
            .map(|v| self.checked((v - self.center) / self.scale))
            .collect();
        if self.options.periodic != [false; 3] {
            let mut remap_idx = Vec::new();
            let mut remap_pts = Vec::new();
            for (i, &p) in points.iter().enumerate() {
                let c = self.canonical(p);
                if c != p {
                    remap_idx.push(i);
                    remap_pts.push(c);
                }
            }
            if !remap_pts.is_empty() {
                let canonical_vals = self.workers.values(self.field, &remap_pts);
                if canonical_vals.len() != remap_idx.len() {
                    self.invalid.store(true, Ordering::Relaxed);
                } else {
                    for (i, v) in remap_idx.into_iter().zip(canonical_vals) {
                        values[i] = self.checked((v - self.center) / self.scale);
                    }
                }
            }
        }
        let grads = raw_grads
            .into_iter()
            .zip(points)
            .map(|(g, &p)| {
                g.map_or_else(
                    || self.gradient(p),
                    |g| g.map(|x| self.checked(x / self.scale)),
                )
            })
            .collect();
        (values, grads)
    }
    fn value(&self, p: Point) -> f64 {
        self.checked((self.field.value(self.canonical(p)) - self.center) / self.scale)
    }
    fn gradient(&self, p: Point) -> Point {
        if let Some(g) = self.field.gradient(p) {
            return g.map(|v| self.checked(v / self.scale));
        }
        std::array::from_fn(|a| {
            let h = (self.options.bounds[1][a] - self.options.bounds[0][a]) * 1e-5;
            let mut lo = p;
            let mut hi = p;
            lo[a] -= h;
            hi[a] += h;
            self.checked((self.field.value(hi) - self.field.value(lo)) / (2. * h * self.scale))
        })
    }
    fn rank(&self, p: Point) -> [i64; 3] {
        let p = self.canonical(p);
        std::array::from_fn(|a| {
            ((p[a] - self.options.bounds[0][a])
                / (self.options.bounds[1][a] - self.options.bounds[0][a])
                * 1e11)
                .round() as i64
        })
    }
    fn bounds(&self) -> [Point; 2] {
        self.options.bounds
    }
    fn check(&self) -> Result<(), String> {
        self.field.check()?;
        if let Some(fields) = self.constraints {
            for field in fields {
                field.check()?;
            }
        }
        if let Some(field) = self.size_field {
            field.check()?;
        }
        Ok(())
    }
    fn band(&self) -> bool {
        matches!(self.options.region, Region::Band { .. })
    }
}

/// Generate a closed solid boundary and conforming tetrahedra directly from a field.
/// Custom functions and grading use the same evaluator in roots, optimization and refinement.
/// Unmet sampled tolerance or invalid topology returns an error, never a partial success.
pub fn generate<F: ScalarField>(field: &F, options: Options) -> Result<Output, MeshingError> {
    generate_with_size(field, None, options)
}

/// Generate with an optional positive spatial target length for tet adaptation.
/// Geometry sizing and gradation remain active. Periodic size traces must match.
pub fn generate_with_size<F: ScalarField>(
    field: &F,
    size_field: Option<&dyn ScalarField>,
    options: Options,
) -> Result<Output, MeshingError> {
    generate_with_features(field, size_field, options, None)
}

/// Whether finite affine hints certify equal complete max-field traces at the ends.
/// This is conservative: each restricted affine equation must have an exact match.
/// A matching trace does not certify that a generated seed has matching cap facets.
pub fn periodic_affine_traces(
    planes: &[[f64; 4]],
    bounds: [Point; 2],
    periodic: [bool; 3],
) -> bool {
    if !(2..=intersection::MAX_CONSTRAINTS).contains(&planes.len()) {
        return false;
    }
    let full = intersection::ConstraintMask::MAX >> (intersection::MAX_CONSTRAINTS - planes.len());
    periodic_affine_region_traces(planes, bounds, periodic, &[full])
}

/// Conservative complete-region trace certificate for a union of intersections.
/// Each conjunction of normalized restricted planes must have an exact end match.
/// Periodic seed nodes and cap facets still require independent validation.
pub fn periodic_affine_region_traces(
    planes: &[[f64; 4]],
    bounds: [Point; 2],
    periodic: [bool; 3],
    regions: &[intersection::ConstraintMask],
) -> bool {
    if !(2..=intersection::MAX_CONSTRAINTS).contains(&planes.len())
        || regions.is_empty()
        || regions.len() > 32
        || (0..3).any(|a| {
            !bounds[0][a].is_finite() || !bounds[1][a].is_finite() || bounds[0][a] >= bounds[1][a]
        })
    {
        return false;
    }
    let allowed =
        intersection::ConstraintMask::MAX >> (intersection::MAX_CONSTRAINTS - planes.len());
    if regions.iter().any(|&m| m == 0 || m & !allowed != 0) {
        return false;
    }
    crate::polyhedral::normalized(planes).is_some_and(|planes| {
        crate::polyhedral::periodic_traces(&planes, bounds, periodic, Some(regions))
    })
}

/// Generate with optional equivalent max-of-affine hints for adaptive Tet4.
/// The complete plane set must have matching traces on requested periodic ends.
/// Hints must describe the same negative sublevel set. Hints
/// whose normalized coefficients are unrepresentable retain scalar behavior.
pub fn generate_with_features<F: ScalarField>(
    field: &F,
    size_field: Option<&dyn ScalarField>,
    options: Options,
    halfspaces: Option<&[[f64; 4]]>,
) -> Result<Output, MeshingError> {
    generate_with_regions(field, size_field, options, halfspaces, None)
}

/// Generate a Tet4 union of intersections using equivalent affine hints.
/// Periodic regions require adaptation and certified complete end traces.
/// Region masks select nonpositive planes; callers own hint equivalence.
pub fn generate_with_regions<F: ScalarField>(
    field: &F,
    size_field: Option<&dyn ScalarField>,
    options: Options,
    halfspaces: Option<&[[f64; 4]]>,
    regions: Option<&[intersection::ConstraintMask]>,
) -> Result<Output, MeshingError> {
    generate_internal(
        field,
        size_field,
        options,
        halfspaces,
        regions,
        None,
        None,
        #[cfg(feature = "experimental-quads")]
        None,
    )
}

/// Unstable borrowed linear diagnostics for the ordinary scalar path.
/// Snapshots precede admission and may belong to a rejected result. The observer
/// must not change field state; meshing options and final checks are unchanged.
#[cfg(feature = "experimental-quads")]
pub fn generate_with_observer<F: ScalarField>(
    field: &F,
    size_field: Option<&dyn ScalarField>,
    options: Options,
    observer: &LinearObserver<'_>,
) -> Result<Output, MeshingError> {
    generate_internal(
        field,
        size_field,
        options,
        None,
        None,
        None,
        None,
        Some(observer),
    )
}

/// Adapt an equivalent retained intersection. Periodic and quadratic feature
/// contexts are not admitted by this interface.
pub fn generate_with_constraints<F: ScalarField>(
    field: &F,
    size_field: Option<&dyn ScalarField>,
    options: Options,
    constraints: &[&dyn ScalarField],
) -> Result<Output, MeshingError> {
    generate_internal(
        field,
        size_field,
        options,
        None,
        None,
        Some(constraints),
        None,
        #[cfg(feature = "experimental-quads")]
        None,
    )
}

/// Research entry point for a preflighted conforming tetrahedral background.
///
/// The caller supplies the complete unsnapped box partition, independently checks
/// its conformity and geometry, and owns the sampling rule. This function retains
/// the ordinary field normalization, snapping, clipping, quality repair and final
/// admission checks. It does not certify that the sampling resolves every feature.
/// Both input arrays are bounded by `max_tetrahedra`; `cells` still sets the original
/// spacing used by snapping. The supplied background uses its original local
/// determinant to retain the BCC path's two-percent volume safeguard.
#[cfg(feature = "experimental-quads")]
pub fn generate_with_background<F: ScalarField>(
    field: &F,
    options: Options,
    points: &[Point],
    tetrahedra: &[crate::Tet],
) -> Result<Output, MeshingError> {
    generate_background_internal(field, options, points, tetrahedra, None)
}

/// Unstable experimental diagnostic entry point. The observer receives each
/// pre-clipping validity scan, including scans after periodic/topology rollback.
/// The nonadaptive path also reports its linear clipping/repair stages, including
/// the state before final admission. Observation does not change meshing options.
#[cfg(feature = "experimental-quads")]
pub fn generate_with_background_observer<F: ScalarField>(
    field: &F,
    options: Options,
    points: &[Point],
    tetrahedra: &[crate::Tet],
    observer: &(dyn Fn(BackgroundObservation<'_>) + Sync),
) -> Result<Output, MeshingError> {
    generate_background_internal(field, options, points, tetrahedra, Some(observer))
}

#[cfg(feature = "experimental-quads")]
fn generate_background_internal<F: ScalarField>(
    field: &F,
    options: Options,
    points: &[Point],
    tetrahedra: &[crate::Tet],
    observer: Option<&(dyn Fn(BackgroundObservation<'_>) + Sync)>,
) -> Result<Output, MeshingError> {
    generate_internal(
        field,
        None,
        options,
        None,
        None,
        None,
        Some(Background {
            points,
            tetrahedra,
            observer,
        }),
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn generate_internal<F: ScalarField>(
    field: &F,
    size_field: Option<&dyn ScalarField>,
    options: Options,
    halfspaces: Option<&[[f64; 4]]>,
    regions: Option<&[intersection::ConstraintMask]>,
    constraints: Option<&[&dyn ScalarField]>,
    background: Option<Background<'_>>,
    #[cfg(feature = "experimental-quads")] linear_observer: Option<&LinearObserver<'_>>,
) -> Result<Output, MeshingError> {
    let mut options = options;
    if options.threads == crate::AUTO_THREADS {
        options.threads = if halfspaces.is_some() || constraints.is_some() {
            1
        } else {
            crate::automatic_threads(options.cells)
        };
    }
    if options.curved_fit && options.order != 2 {
        return Err(MeshingError::InvalidOptions(
            "curved_fit requires order 2".into(),
        ));
    }
    if let Some(fields) = constraints
        && (!(2..=intersection::MAX_CONSTRAINTS).contains(&fields.len())
            || options.adapt.is_none()
            || options.periodic.iter().any(|&v| v)
            || options.order != 1
            || options.threads != 1
            || options.interior_refine_nodes != 0
            || options.optimize_passes > 20
            || !matches!(options.region, Region::Negative))
    {
        return Err(MeshingError::InvalidOptions(
            "retained adaptive constraints require bounded nonperiodic Tet4 and one worker".into(),
        ));
    }
    if let Some(groups) = regions {
        let count = halfspaces.map_or(0, <[_]>::len);
        if !(2..=intersection::MAX_CONSTRAINTS).contains(&count)
            || groups.is_empty()
            || groups.len() > 32
            || (options.periodic.iter().any(|&axis| axis) && options.adapt.is_none())
        {
            return Err(MeshingError::InvalidOptions(
                "bounded affine planes and 1..32 regions required; periodic regions need adaptation".into(),
            ));
        }
        let allowed = intersection::ConstraintMask::MAX >> (intersection::MAX_CONSTRAINTS - count);
        if groups.iter().any(|&m| m == 0 || m & !allowed != 0) {
            return Err(MeshingError::InvalidOptions(
                "nonempty valid region masks required".into(),
            ));
        }
    }
    if let Some(planes) = halfspaces
        && (!(2..=intersection::MAX_CONSTRAINTS).contains(&planes.len())
            || planes
                .iter()
                .any(|p| p.iter().any(|x| !x.is_finite()) || p[..3] == [0.; 3])
            || (options.adapt.is_none() && regions.is_none())
            || !matches!(options.region, Region::Negative)
            || options.order != 1
            || options.threads != 1
            || options.interior_refine_nodes != 0
            || options.optimize_passes > 20)
    {
        return Err(MeshingError::InvalidOptions("affine features require bounded finite planes, adaptive Tet4, one worker and no interior-refinement request".into()));
    }
    let halfspaces = halfspaces.and_then(crate::polyhedral::normalized);
    if let Some(planes) = &halfspaces
        && !crate::polyhedral::periodic_traces(planes, options.bounds, options.periodic, regions)
    {
        return Err(MeshingError::InvalidOptions(
            "periodic features require matching affine end traces".into(),
        ));
    }
    if size_field.is_some() && options.adapt.is_none() {
        return Err(MeshingError::InvalidOptions(
            "size_field requires adaptation".into(),
        ));
    }
    let [lo, hi] = options.bounds;
    if !(0..3).all(|a| {
        lo[a].is_finite()
            && hi[a].is_finite()
            && hi[a] > lo[a]
            && (hi[a] - lo[a]).is_finite()
            && (hi[a] - lo[a]) * 1e-5 > f64::EPSILON * lo[a].abs().max(hi[a].abs())
            && (4..=128).contains(&options.cells[a])
    }) || !options.geometry_tolerance.is_finite()
        || options.geometry_tolerance <= 0.
        || !options.snap.is_finite()
        || !(0.0..=0.2).contains(&options.snap)
        || options.threads > 256
        || options.optimize_passes > 100
        || !options.minimum_quality.is_finite()
        || !(0.0..=1.).contains(&options.minimum_quality)
        || options.max_tetrahedra == 0
    {
        return Err(MeshingError::InvalidOptions("finite, representable positive bounds; cells 4..128; positive tolerance/budget; snap 0..0.2; threads <=256; passes <=100; minimum_quality in 0..1 required".into()));
    }
    let center = match options.region {
        Region::Negative => 0.,
        Region::Band { lower, upper } => {
            if !lower.is_finite()
                || !upper.is_finite()
                || lower >= upper
                || !(upper - lower).is_finite()
            {
                return Err(MeshingError::InvalidOptions(
                    "band endpoints must be finite and strictly increasing".into(),
                ));
            }
            lower / 2. + upper / 2.
        }
    };
    let mut scale: f64 = match options.region {
        Region::Negative => 0.,
        Region::Band { lower, upper } => (upper - lower) / 2.,
    };
    for x in [0., 0.23, 0.61, 1.] {
        for y in [0., 0.23, 0.61, 1.] {
            for z in [0., 0.23, 0.61, 1.] {
                let p = std::array::from_fn(|a| lo[a] + [x, y, z][a] * (hi[a] - lo[a]));
                let v = field.value(p) - center;
                if !v.is_finite() {
                    return Err(MeshingError::GenerationFailed(
                        "nonfinite field value".into(),
                    ));
                }
                scale = scale.max(v.abs());
            }
        }
    }
    if scale == 0. {
        return Err(MeshingError::GenerationFailed(
            "field is zero on all preflight samples; no resolved solid boundary".into(),
        ));
    }
    let context = Context {
        workers: &crate::workers::Workers::new(options.threads),
        field,
        constraints,
        halfspaces: halfspaces.as_deref(),
        halfspace_regions: halfspaces.as_ref().and(regions),
        size_field,
        background,
        #[cfg(feature = "experimental-quads")]
        linear_observer,
        options,
        center,
        scale,
        optimizer_length: (0..3).map(|a| hi[a] - lo[a]).product::<f64>().cbrt(),
        invalid: AtomicBool::new(false),
        gaps_resolved: false,
    };
    // Inspect raw field traces before canonicalizing opposite faces.
    for axis in 0..3 {
        if !options.periodic[axis] {
            continue;
        }
        let mut size_samples = Vec::new();
        for i in 0..11 {
            for j in 0..11 {
                let mut p = lo;
                p[(axis + 1) % 3] += (hi[(axis + 1) % 3] - lo[(axis + 1) % 3]) * i as f64 / 10.;
                p[(axis + 2) % 3] += (hi[(axis + 2) % 3] - lo[(axis + 2) % 3]) * j as f64 / 10.;
                let mut q = p;
                q[axis] = hi[axis];
                if size_field.is_some() {
                    size_samples.extend([p, q]);
                }
                let difference = (field.value(p) - field.value(q)) / scale;
                if !difference.is_finite() || difference.abs() > 1e-8 {
                    return Err(MeshingError::InvalidOptions(format!(
                        "field/grading is incompatible with periodic axis {axis}"
                    )));
                }
            }
        }
        if let Some(size) = size_field {
            let values = size.values(&size_samples);
            if values.len() != size_samples.len()
                || values
                    .iter()
                    .any(|value| !value.is_finite() || *value <= 0.)
            {
                return Err(MeshingError::InvalidOptions(
                    "size_field must return finite positive lengths".into(),
                ));
            }
            if values
                .as_chunks::<2>()
                .0
                .iter()
                .any(|pair| (pair[0] - pair[1]).abs() > 1e-8 * pair[0].max(pair[1]))
            {
                return Err(MeshingError::InvalidOptions(format!(
                    "size_field is incompatible with periodic axis {axis}"
                )));
            }
        }
    }
    // Two walls closer than a cell hide between lattice nodes: resolve them
    // on a locally refined lattice.
    let gaps_resolved = context.background.is_none()
        && context.constraints.is_none()
        && context.halfspaces.is_none();
    let gap_resolution = if gaps_resolved {
        Some(resolve_gaps(&context).map_err(MeshingError::GenerationFailed)?)
    } else {
        None
    };
    let refined_lattice_edges = match &gap_resolution {
        Some(GapResolution::Refined { splits, .. }) => *splits,
        _ => 0,
    };
    let (context, initial_lattice) = match &gap_resolution {
        Some(GapResolution::Refined {
            points, tetrahedra, ..
        }) => (
            Context {
                background: Some(Background {
                    points,
                    tetrahedra,
                    #[cfg(feature = "experimental-quads")]
                    observer: None,
                }),
                gaps_resolved,
                ..context
            },
            None,
        ),
        Some(GapResolution::Unchanged { points, values }) => (
            Context {
                gaps_resolved,
                ..context
            },
            Some((points.as_slice(), values.as_slice())),
        ),
        None => (
            Context {
                gaps_resolved,
                ..context
            },
            None,
        ),
    };
    // The refined lattice is not an input: only a caller's background is checked.
    if !matches!(gap_resolution, Some(GapResolution::Refined { .. }))
        && let Some(background) = context.background
    {
        validate_background(background, &context).map_err(MeshingError::InvalidOptions)?;
    }
    context.check().map_err(MeshingError::GenerationFailed)?;
    if !(1..=2).contains(&options.order) {
        return Err(MeshingError::InvalidOptions("order must be 1 or 2".into()));
    }
    // Adaptation cannot always close the geometry or the shape of what it
    // coarsened. When the final checks refuse its mesh, the uniform lattice
    // mesh of the same field is returned instead, and says so.
    let lattice = context.without_adaptation();
    let mut adaptation_abandoned = false;
    let mut attempt = build(&context, initial_lattice);
    // Retained constraints and half-spaces have no lattice route to fall back on.
    if options.adapt.is_some()
        && context.constraints.is_none()
        && context.halfspaces.is_none()
        && attempt.as_ref().is_err_and(|error| {
            [
                "sampled geometry error",
                "minimum MMG quality",
                "lie outside the solid",
                "inverted tetrahedron",
                "two-manifold",
                "periodic cap node",
                "periodic triangle mismatch",
                "periodic node match",
                "periodic edge/corner",
                "crosses a periodic plane",
            ]
            .iter()
            .any(|gate| error.contains(gate))
        })
    {
        let fallback = build(&lattice, initial_lattice);
        if fallback.is_ok() {
            adaptation_abandoned = true;
            attempt = fallback;
        }
    }
    let result = attempt.and_then(|mut output| {
        output.diagnostics.adaptation_abandoned = adaptation_abandoned;
        output.diagnostics.refined_lattice_edges = refined_lattice_edges;
        if options.order == 2 {
            let mut elements = crate::quadratic::elevate(
                &output.mesh,
                &output.boundary_tags,
                &context,
                context.threshold(),
                options.periodic,
            )?;
            if options.curved_fit {
                elements.fit = Some(crate::quadratic::improve(
                    &mut elements,
                    &context,
                    context.threshold(),
                    options.periodic,
                )?);
            }
            let periodic_pairs = crate::quadratic::node_pairs(
                &elements.points,
                &elements.surface,
                options.bounds,
                options.periodic,
            )?;
            share_image_coordinates(&mut elements.points, &periodic_pairs);
            output.diagnostics.volume = elements
                .tets
                .iter()
                .map(|tet| crate::quadratic::signed_volume(&tet.map(|i| elements.points[i])))
                .sum();
            output.quadratic = Some(QuadraticOutput {
                elements,
                periodic_pairs,
            });
        }
        Ok(output)
    });
    if context.invalid.load(Ordering::Relaxed) || lattice.invalid.load(Ordering::Relaxed) {
        return Err(MeshingError::GenerationFailed(
            "field or gradient returned nonfinite values".into(),
        ));
    }
    result.map_err(MeshingError::GenerationFailed)
}

// Every closed surface edge has two incident triangles, and every vertex link
// must be one cycle. Edge counts alone miss two shells touching at one vertex.
pub(crate) fn nonmanifold_vertices(surface: &[[usize; 3]], point_count: usize) -> Vec<usize> {
    let mut links = vec![Vec::<[usize; 2]>::new(); point_count];
    let mut edges = HashMap::<[usize; 2], usize>::new();
    for &[a, b, c] in surface {
        links[a].push([b, c]);
        links[b].push([c, a]);
        links[c].push([a, b]);
        for [i, j] in [[a, b], [b, c], [c, a]] {
            *edges.entry([i.min(j), i.max(j)]).or_default() += 1;
        }
    }
    let mut bad = vec![false; point_count];
    for (edge, count) in edges {
        if count != 2 {
            for v in edge {
                bad[v] = true;
            }
        }
    }
    for (v, link) in links.iter().enumerate() {
        if bad[v] || link.is_empty() {
            continue;
        }
        let mut reached = vec![link[0][0]];
        let mut cursor = 0;
        while cursor < reached.len() {
            let current = reached[cursor];
            cursor += 1;
            for &[a, b] in link {
                let next = if a == current {
                    b
                } else if b == current {
                    a
                } else {
                    continue;
                };
                if !reached.contains(&next) {
                    reached.push(next);
                }
            }
        }
        // Degree two is already established by the edge counts above.
        bad[v] = reached.len() != link.len();
    }
    bad.into_iter()
        .enumerate()
        .filter_map(|(i, bad)| bad.then_some(i))
        .collect()
}

/// Match every material cap node and facet, then verify complete node classes.
/// A wall may touch a box edge/corner without a positive-area cap on that
/// axis. Its empty opposite image needs no node; all existing images must
/// still be connected by the returned translational pairs.
pub(crate) fn periodic_pairs<const N: usize>(
    points: &[Point],
    surface: &[[usize; N]],
    bounds: [Point; 2],
    periodic: [bool; 3],
) -> Result<[Vec<[usize; 2]>; 3], String> {
    fn root(parent: &mut [usize], mut node: usize) -> usize {
        while parent[node] != node {
            parent[node] = parent[parent[node]];
            node = parent[node];
        }
        node
    }
    let [lo, hi] = bounds;
    let mut pairs: [Vec<[usize; 2]>; 3] = std::array::from_fn(|_| Vec::new());
    let mut parent: Vec<_> = (0..points.len()).collect();
    for (a, pair) in pairs.iter_mut().enumerate() {
        if !periodic[a] {
            continue;
        }
        // Transverse box corners remain distinct within each face.
        let key = |p: Point| {
            std::array::from_fn::<_, 3, _>(|axis| {
                if axis == a {
                    0
                } else {
                    ((p[axis] - lo[axis]) / (hi[axis] - lo[axis]) * 1e11).round() as i64
                }
            })
        };
        let mut maps = [BTreeMap::new(), BTreeMap::new()];
        let mut cap_nodes = [
            std::collections::BTreeSet::new(),
            std::collections::BTreeSet::new(),
        ];
        let mut faces = [Vec::new(), Vec::new()];
        for f in surface {
            for (side, &value) in [lo[a], hi[a]].iter().enumerate() {
                if f[..3].iter().all(|&i| points[i][a] == value) {
                    if !f.iter().all(|&i| points[i][a] == value) {
                        return Err(format!("periodic cap node leaves axis {a} plane"));
                    }
                    cap_nodes[side].extend(f.iter().copied());
                    let mut keys = f.map(|i| key(points[i]));
                    keys.sort_unstable();
                    faces[side].push(keys);
                }
            }
        }
        for (i, &p) in points.iter().enumerate() {
            for (side, &value) in [lo[a], hi[a]].iter().enumerate() {
                if p[a] == value && maps[side].insert(key(p), i).is_some() {
                    return Err("ambiguous periodic node match".into());
                }
            }
        }
        for side in 0..2 {
            if maps[side]
                .iter()
                .any(|(k, i)| !maps[1 - side].contains_key(k) && cap_nodes[side].contains(i))
            {
                return Err(format!("periodic cap node mismatch on axis {a}"));
            }
        }
        for (k, &i) in &maps[0] {
            if let Some(&j) = maps[1].get(k) {
                pair.push([i, j]);
                let ri = root(&mut parent, i);
                let rj = root(&mut parent, j);
                parent[rj] = ri;
            }
        }
        faces.iter_mut().for_each(|f| f.sort_unstable());
        if faces[0] != faces[1] {
            return Err(format!("periodic triangle mismatch on axis {a}"));
        }
    }
    let mut classes = BTreeMap::new();
    for (i, p) in points.iter().enumerate() {
        if !(0..3).any(|a| periodic[a] && (p[a] == lo[a] || p[a] == hi[a])) {
            continue;
        }
        let key = std::array::from_fn::<_, 3, _>(|a| {
            let x = if periodic[a] && p[a] == hi[a] {
                lo[a]
            } else {
                p[a]
            };
            ((x - lo[a]) / (hi[a] - lo[a]) * 1e11).round() as i64
        });
        let representative = root(&mut parent, i);
        if classes
            .insert(key, representative)
            .is_some_and(|old| old != representative)
        {
            return Err("disconnected periodic edge/corner node class".into());
        }
    }
    Ok(pairs)
}

/// Give the periodic images of a node bitwise identical coordinates in the
/// plane of their faces, the low-side image being the reference.
///
/// A pair of images that agree only to rounding can straddle a rounding
/// boundary of the coordinate keys that match images, and would then no
/// longer be recognized. Snapped lattice nodes get one position per class at
/// the source, and every later operation moves images alike, so this finds
/// nothing to do on the meshes of the periodic bench. It runs once, before
/// the final checks, for inputs that reach them some other way.
pub(crate) fn weld_periodic_images(points: &mut [Point], bounds: [Point; 2], periodic: [bool; 3]) {
    // Allow for rounding in the projection on the opposite face.
    const REACH: f64 = 1e-9;
    let [lo, hi] = bounds;
    // Twice, so that the four or eight images of an edge or corner node agree.
    for _ in 0..2 {
        for a in (0..3).filter(|&a| periodic[a]) {
            let others = [(a + 1) % 3, (a + 2) % 3];
            let reach = others.map(|b| REACH * (hi[b] - lo[b]));
            let cell = |p: Point| -> [i64; 2] {
                std::array::from_fn(|k| ((p[others[k]] - lo[others[k]]) / reach[k]).floor() as i64)
            };
            let mut low = HashMap::<[i64; 2], Vec<usize>>::new();
            for (i, p) in points.iter().enumerate() {
                if p[a] == lo[a] {
                    low.entry(cell(*p)).or_default().push(i);
                }
            }
            for j in 0..points.len() {
                if points[j][a] != hi[a] {
                    continue;
                }
                let c = cell(points[j]);
                let mut images = (-1..=1)
                    .flat_map(|u| (-1..=1).map(move |v| [c[0] + u, c[1] + v]))
                    .filter_map(|key| low.get(&key))
                    .flatten()
                    .copied()
                    .filter(|&i| {
                        (0..2).all(|k| {
                            (points[i][others[k]] - points[j][others[k]]).abs() <= reach[k]
                        })
                    });
                // A supplied mesh can have distinct cap nodes closer than
                // the search reach. Leave that case to the cap-pair check.
                if let Some(i) = images.next()
                    && images.next().is_none()
                {
                    for b in others {
                        points[j][b] = points[i][b];
                    }
                }
            }
        }
    }
}

/// Give the periodic images of a snapped lattice node one position.
///
/// Each image is projected onto the wall from its own side of the box, and a
/// periodic field agrees between the two sides only to rounding. The lattice
/// positions are still exact here, so the images of a node are known without
/// a tolerance: the first one decides, and the others take its coordinates
/// in the planes they share.
fn share_snapped_images<F: ScalarField>(
    points: &mut [Point],
    values: &mut [f64],
    lattice: &[Point],
    g: &Context<F>,
) {
    if g.options.periodic == [false; 3] {
        return;
    }
    let mut first = HashMap::new();
    for i in 0..lattice.len() {
        let p = lattice[i];
        if !(0..3).any(|a| {
            g.options.periodic[a]
                && (p[a] == g.options.bounds[0][a] || p[a] == g.options.bounds[1][a])
        }) {
            continue;
        }
        let reference = *first.entry(g.lattice_key(p)).or_insert(i);
        if reference == i {
            continue;
        }
        for a in 0..3 {
            if lattice[i][a] == lattice[reference][a] {
                points[i][a] = points[reference][a];
            }
        }
        values[i] = values[reference];
    }
}

/// Give paired periodic nodes bitwise identical coordinates in the plane of
/// their faces. Images projected onto the wall separately agree only to
/// rounding; the low-side node of each pair is the reference.
fn share_image_coordinates(points: &mut [Point], pairs: &[Vec<[usize; 2]>; 3]) {
    // Twice, so that the four or eight images of an edge or corner node agree.
    for _ in 0..2 {
        for (axis, pairs) in pairs.iter().enumerate() {
            for &[low, high] in pairs {
                for a in (0..3).filter(|&a| a != axis) {
                    points[high][a] = points[low][a];
                }
            }
        }
    }
}

fn finish<F: ScalarField>(mesh: Mesh, g: &Context<F>) -> Result<Output, String> {
    finish_with_constraints(mesh, g, None)
}
/// Whether the final checks accept `mesh`, skipping the sampled coverage measurement.
fn accepted<F: ScalarField>(mesh: &Mesh, g: &Context<F>) -> bool {
    check(copy_mesh(mesh), g, None, false, &Measured::default()).is_ok()
}
fn finish_with_constraints<F: ScalarField>(
    mesh: Mesh,
    g: &Context<F>,
    constraints: Option<&[intersection::ConstraintMask]>,
) -> Result<Output, String> {
    check(mesh, g, constraints, true, &Measured::default()).map_err(String::from)
}
fn check<F: ScalarField>(
    mut mesh: Mesh,
    g: &Context<F>,
    constraints: Option<&[intersection::ConstraintMask]>,
    report: bool,
    measured: &Measured,
) -> Result<Output, TrialError> {
    use TrialError::Rejected;
    weld_periodic_images(&mut mesh.points, g.bounds(), g.options.periodic);
    observe_linear(g, "final-linear", &mesh);
    let mut volume = 0.;
    let mut minimum: f64 = 1.;
    let mut elements_below_quality_01 = 0;
    for t in &mesh.tets {
        let p = t.map(|i| mesh.points[i]);
        let det = determinant(p);
        if !det.is_finite() || det <= 0. {
            return Err(Rejected("invalid or inverted tetrahedron".into()));
        }
        volume += det / 6.;
        let q = quality(p).powf(1.5);
        if !q.is_finite() || q <= 0. {
            return Err(Rejected(
                "nonfinite or nonpositive tetrahedron quality".into(),
            ));
        }
        minimum = minimum.min(q);
        elements_below_quality_01 += usize::from(q < 0.1);
    }
    let mut tags = Vec::new();
    let mut error: f64 = 0.;
    let mut worst_point = [0.; 3];
    let mut observe_distance = |point: Point, distance: f64| {
        if distance > error {
            error = distance;
            worst_point = point;
        }
    };
    let mut unmeasured_facets = Vec::new();
    let [lo, hi] = g.bounds();
    for (index, f) in mesh.surface.iter().enumerate() {
        let p = f.map(|i| mesh.points[i]);
        let mut tag = 0;
        for a in 0..3 {
            if p.iter().all(|v| v[a] == lo[a]) {
                tag = 1 + 2 * a as u8;
            }
            if p.iter().all(|v| v[a] == hi[a]) {
                tag = 2 + 2 * a as u8;
            }
        }
        tags.push(tag);
        let features = constraints.map_or(0u64, |masks| {
            f.iter()
                .fold(u64::MAX, |common, &v| common & u64::from(masks[v]))
        });
        if tag == 0 && constraints.is_some() && features == 0 {
            return Err(Rejected(
                "retained boundary facet has no supporting constraint".into(),
            ));
        }
        if let Some((distance, at)) = measured
            .of(&mesh, index)
            .filter(|_| tag == 0 && constraints.is_none())
        {
            observe_distance(at, distance);
        } else if tag == 0 || constraints.is_some() {
            // A chord lying in a box plane must follow the wall/plane curve inside
            // that plane. The full gradient measures the distance to the unclipped
            // wall, which can pass much closer outside the box, so it under-reports
            // curve error. Only the adaptive path, which refines curve chords by this
            // measure, holds its samples in the plane.
            if let Some(fields) = g.constraints.filter(|_| constraints.is_some()) {
                for sample in facet_samples(p, [lo, hi], g.holds_samples()) {
                    let distance = if features == 0 {
                        crate::projection::positive_constraint_distance(
                            fields,
                            sample.0,
                            g.bounds(),
                        )
                    } else {
                        crate::projection::constraint_distance(
                            fields,
                            features,
                            sample.0,
                            sample.1,
                            g.bounds(),
                        )
                    };
                    observe_distance(sample.0, distance);
                }
            } else {
                unmeasured_facets.push(*f);
            }
        }
    }
    if !unmeasured_facets.is_empty() {
        measure_facets_dedup(
            &mesh.points,
            &unmeasured_facets,
            g,
            g.holds_samples(),
            |_, d, at| {
                observe_distance(at, d);
            },
        )?;
    }
    if !nonmanifold_vertices(&mesh.surface, mesh.points.len()).is_empty() {
        return Err(Rejected(
            "solid boundary is not a closed two-manifold at its edges or vertices".into(),
        ));
    }
    if !error.is_finite() || error > g.options.geometry_tolerance {
        return Err(Rejected(format!(
            "sampled geometry error {error:e} exceeds tolerance {:e}; increase resolution or budget (worst sample at {worst_point:?})",
            g.options.geometry_tolerance
        )));
    }
    // After the surface check: a coarse concave wall also leaves samples outside.
    // A cut of the gap-resolved lattice has no bridge to find; coarsening by
    // adaptation can make one.
    if constraints.is_none()
        && (!g.gaps_resolved || g.options.adapt.is_some())
        && let outside = elements_outside(&mesh, g)?
        && let Some(&(_, distance, at)) = outside.iter().max_by(|a, b| a.1.total_cmp(&b.1))
    {
        let count = outside.len();
        return Err(Rejected(format!(
            "{count} element(s) lie outside the solid, by up to {distance:e} near {at:?}: \
             two surfaces are closer than a cell there and the mesh bridges them; \
             increase resolution"
        )));
    }
    let pairs = periodic_pairs(&mesh.points, &mesh.surface, g.bounds(), g.options.periodic)
        .map_err(Rejected)?;
    share_image_coordinates(&mut mesh.points, &pairs);
    let empty = mesh.tets.is_empty();
    if !empty && minimum < g.options.minimum_quality {
        return Err(Rejected(format!(
            "minimum MMG quality {minimum:e} is below required {:e}; mesh rejected ({} elements below 0.1). Improve resolution/optimization or use a quality remesher",
            g.options.minimum_quality, elements_below_quality_01
        )));
    }
    let coverage = if report && constraints.is_none() && g.halfspaces.is_none() {
        let wall: Vec<[Point; 3]> = mesh
            .surface
            .iter()
            .zip(&tags)
            .filter(|(_, tag)| **tag == 0)
            .map(|(f, _)| f.map(|i| mesh.points[i]))
            .collect();
        wall_coverage(&wall, g)?
    } else {
        0.
    };
    Ok(Output {
        quadratic: None,
        mesh,
        boundary_tags: tags,
        periodic_pairs: pairs,
        diagnostics: Diagnostics {
            retained_constraints: g.constraints.map_or(0, <[_]>::len),
            polyhedral_constraints: g.halfspaces.map_or(0, <[_]>::len),
            polyhedral_regions: g.halfspace_regions.map_or(0, <[_]>::len),
            empty,
            volume,
            minimum_mmg_quality: if empty { 0. } else { minimum },
            maximum_sampled_surface_error: error,
            maximum_sampled_coverage_error: coverage,
            elements_below_quality_01,
            reverted_snap_vertices: 0,
            defeaturing_moves: 0,
            removed_bridging_elements: 0,
            refined_lattice_edges: 0,
            balanced_wall_vertices: 0,
            improved_elements: 0,
            adaptation_abandoned: false,
            inserted_interior_nodes: 0,
            adapt: None,
        },
    })
}

/// Share of the geometry tolerance that refinement and optimization work to.
/// They steer by cheaper estimates than the final gate, which measures the
/// distance walked to the wall; the margin keeps a facet they accept from
/// failing the gate on that difference. Envelope meshers keep the same kind of slack.
const WORKING_TOLERANCE: f64 = 0.9;
/// Interior samples per lattice edge when looking for hidden walls.
const GAP_SAMPLES: usize = 7;
/// Items between two calls of `check` in the loops that do no field work of
/// their own. A caller may look at its interruption flag only once in many
/// calls, so a long loop has to call often to stay interruptible.
const POLL: usize = 16;
/// A hidden excursion shallower than this fraction of the geometry tolerance
/// is a wall grazing the edge, not a gap.
const GAP_DEPTH: f64 = 0.25;

// Distinguish both voids of a band. A sample on a wall supports neither side.
fn gap_side(value: f64, band: bool, threshold: f64) -> i8 {
    if band && value < -threshold {
        -1
    } else if value > threshold {
        1
    } else if value < threshold && (!band || value > -threshold) {
        2
    } else {
        0
    }
}

enum GapResolution {
    Unchanged {
        points: Vec<Point>,
        values: Vec<f64>,
    },
    Refined {
        points: Vec<Point>,
        tetrahedra: Vec<crate::Tet>,
        splits: usize,
    },
}

/// Enumerate every unique BCC lattice edge `(a, b)` with `a < b` directly,
/// along with its direction slot (`0..13`) and physical length, avoiding
/// constructing the full 12-tets-per-cell BCC mesh when no gap exists.
fn for_each_bcc_edge<F: ScalarField>(
    points: &[Point],
    g: &Context<F>,
    step: Point,
    mut visit: impl FnMut([usize; 2], usize, f64) -> Result<(), String>,
) -> Result<(), String> {
    let [nx, ny, nz] = g.options.cells;
    let center_start = (nx + 1) * (ny + 1) * (nz + 1);
    let id = |x: usize, y: usize, z: usize| x + (nx + 1) * (y + (ny + 1) * z);
    let center = |x: usize, y: usize, z: usize| center_start + x + nx * (y + ny * z);
    let diag_len = 0.5 * (step[0] * step[0] + step[1] * step[1] + step[2] * step[2]).sqrt();
    let xy_len = step[0].hypot(step[1]);
    let xz_len = step[0].hypot(step[2]);
    let yz_len = step[1].hypot(step[2]);

    // 0, 1, 2: grid axis edges.
    for z in 0..=nz {
        g.check()?;
        for y in 0..=ny {
            for x in 0..nx {
                visit([id(x, y, z), id(x + 1, y, z)], 0, step[0])?;
            }
        }
    }
    for z in 0..=nz {
        g.check()?;
        for y in 0..ny {
            for x in 0..=nx {
                visit([id(x, y, z), id(x, y + 1, z)], 1, step[1])?;
            }
        }
    }
    for z in 0..nz {
        g.check()?;
        for y in 0..=ny {
            for x in 0..=nx {
                visit([id(x, y, z), id(x, y, z + 1)], 2, step[2])?;
            }
        }
    }
    // 3, 4, 5, 6: corner-to-center body diagonals (4 unsigned directions).
    for z in 0..nz {
        g.check()?;
        for y in 0..ny {
            for x in 0..nx {
                let c = center(x, y, z);
                // (dx, dy, dz) -> direction slot based on signs of (0.5-dx, 0.5-dy, 0.5-dz) up to negation:
                // (0,0,0)/(1,1,1) -> 3; (1,0,0)/(0,1,1) -> 4; (0,1,0)/(1,0,1) -> 5; (0,0,1)/(1,1,0) -> 6.
                let corners = [
                    (id(x, y, z), 3),
                    (id(x + 1, y, z), 4),
                    (id(x, y + 1, z), 5),
                    (id(x + 1, y + 1, z), 6),
                    (id(x, y, z + 1), 6),
                    (id(x + 1, y, z + 1), 5),
                    (id(x, y + 1, z + 1), 4),
                    (id(x + 1, y + 1, z + 1), 3),
                ];
                for (corner, dir) in corners {
                    visit([corner, c], dir, diag_len)?;
                }
            }
        }
    }
    // Center-to-center axis edges share direction slots 0, 1, 2.
    for z in 0..nz {
        g.check()?;
        for y in 0..ny {
            for x in 0..nx.saturating_sub(1) {
                visit([center(x, y, z), center(x + 1, y, z)], 0, step[0])?;
            }
            if y + 1 < ny {
                for x in 0..nx {
                    visit([center(x, y, z), center(x, y + 1, z)], 1, step[1])?;
                }
            }
            if z + 1 < nz {
                for x in 0..nx {
                    visit([center(x, y, z), center(x, y, z + 1)], 2, step[2])?;
                }
            }
        }
    }
    // 7..13: rank-selected boundary face diagonals.
    // z = 0 and z = nz (slots 7: +x+y, 8: +x-y)
    for zb in [0, nz] {
        for y in 0..ny {
            for x in 0..nx {
                let face = [
                    id(x, y, zb),
                    id(x + 1, y, zb),
                    id(x + 1, y + 1, zb),
                    id(x, y + 1, zb),
                ];
                let pivot = (0..4).min_by_key(|&i| g.rank(points[face[i]])).unwrap();
                let (u, v) = (face[pivot], face[(pivot + 2) % 4]);
                let e = [u.min(v), u.max(v)];
                let dir = if pivot % 2 == 0 { 7 } else { 8 };
                visit(e, dir, xy_len)?;
            }
        }
    }
    // y = 0 and y = ny (slots 9: +x+z, 10: +x-z)
    for yb in [0, ny] {
        for z in 0..nz {
            for x in 0..nx {
                let face = [
                    id(x, yb, z),
                    id(x + 1, yb, z),
                    id(x + 1, yb, z + 1),
                    id(x, yb, z + 1),
                ];
                let pivot = (0..4).min_by_key(|&i| g.rank(points[face[i]])).unwrap();
                let (u, v) = (face[pivot], face[(pivot + 2) % 4]);
                let e = [u.min(v), u.max(v)];
                let dir = if pivot % 2 == 0 { 9 } else { 10 };
                visit(e, dir, xz_len)?;
            }
        }
    }
    // x = 0 and x = nx (slots 11: +y+z, 12: +y-z)
    for xb in [0, nx] {
        for z in 0..nz {
            for y in 0..ny {
                let face = [
                    id(xb, y, z),
                    id(xb, y + 1, z),
                    id(xb, y + 1, z + 1),
                    id(xb, y, z + 1),
                ];
                let pivot = (0..4).min_by_key(|&i| g.rank(points[face[i]])).unwrap();
                let (u, v) = (face[pivot], face[(pivot + 2) % 4]);
                let e = [u.min(v), u.max(v)];
                let dir = if pivot % 2 == 0 { 11 } else { 12 };
                visit(e, dir, yz_len)?;
            }
        }
    }
    Ok(())
}

fn build_bcc_tets<F: ScalarField>(
    points: &[Point],
    g: &Context<F>,
) -> Result<Vec<crate::Tet>, String> {
    let [nx, ny, nz] = g.options.cells;
    let center_start = (nx + 1) * (ny + 1) * (nz + 1);
    let id = |x: usize, y: usize, z: usize| x + (nx + 1) * (y + (ny + 1) * z);
    let cube_faces = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [3, 7, 6, 2],
        [0, 4, 7, 3],
        [1, 2, 6, 5],
    ];
    let mut tets: Vec<crate::Tet> = Vec::with_capacity(nx * ny * nz * 12);
    for z in 0..nz {
        g.check()?;
        for y in 0..ny {
            for x in 0..nx {
                let corners = [
                    id(x, y, z),
                    id(x + 1, y, z),
                    id(x + 1, y + 1, z),
                    id(x, y + 1, z),
                    id(x, y, z + 1),
                    id(x + 1, y, z + 1),
                    id(x + 1, y + 1, z + 1),
                    id(x, y + 1, z + 1),
                ];
                let c = center_start + x + nx * (y + ny * z);
                for (fi, face) in cube_faces.iter().enumerate() {
                    let face = face.map(|i| corners[i]);
                    let coord = [z, z, y, y, x, x][fi];
                    let positive = fi % 2 == 1;
                    if (positive && coord == [nz, nz, ny, ny, nx, nx][fi] - 1)
                        || (!positive && coord == 0)
                    {
                        // The same diagonal on both periodic faces.
                        let pivot = (0..4).min_by_key(|&i| g.rank(points[face[i]])).unwrap();
                        for k in 1..3 {
                            tets.push([
                                c,
                                face[pivot],
                                face[(pivot + k) % 4],
                                face[(pivot + k + 1) % 4],
                            ]);
                        }
                    } else if positive {
                        let neighbor = c + [nx * ny, nx * ny, nx, nx, 1, 1][fi];
                        for j in 0..4 {
                            tets.push([c, neighbor, face[j], face[(j + 1) % 4]]);
                        }
                    }
                }
            }
        }
    }
    Ok(tets)
}

/// The BCC lattice with every edge that hides two walls split inside the gap,
/// and the number of splits; or the unchanged initial lattice and values when
/// no edge hides a gap so `build` can reuse them without re-evaluating.
///
/// An edge whose ends lie on one side of the wall can still pass through the
/// other side: two walls closer than a cell. Unsplit, the lattice either
/// bridges the gap with elements or drops the film of solid inside it.
/// Samples are taken at canonical points, so periodic images split alike.
fn resolve_gaps<F: ScalarField>(g: &Context<F>) -> Result<GapResolution, String> {
    let mut profile = crate::profile::Profile::new("resolve_gaps");
    let o = g.options;
    let [nx, ny, nz] = o.cells;
    let [lo, hi] = o.bounds;
    let step: Point = std::array::from_fn(|a| (hi[a] - lo[a]) / o.cells[a] as f64);
    let mut points = Vec::with_capacity((nx + 1) * (ny + 1) * (nz + 1) + nx * ny * nz);
    for z in 0..=nz {
        for y in 0..=ny {
            for x in 0..=nx {
                let ijk = [x, y, z];
                points.push(std::array::from_fn(|a| {
                    if ijk[a] == o.cells[a] {
                        hi[a]
                    } else {
                        lo[a] + ijk[a] as f64 * step[a]
                    }
                }));
            }
        }
    }
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                points.push(std::array::from_fn(|a| {
                    lo[a] + ([x, y, z][a] as f64 + 0.5) * step[a]
                }));
            }
        }
    }
    let residual = |v: f64| if g.band() { v.abs() - g.threshold() } else { v };
    let side = |v| gap_side(v, g.band(), g.threshold());
    let mut values: Vec<f64> = Vec::with_capacity(points.len());
    for chunk in points.chunks(1 << 16) {
        g.check()?;
        values.extend(g.values(chunk));
        if g.invalid.load(Ordering::Relaxed) {
            return Err("nonfinite field batch".into());
        }
    }
    profile.mark("initial_lattice_eval");

    let bound = g
        .field
        .lipschitz_bound()
        .filter(|l| l.is_finite() && *l >= 0.);
    // Precompute exact 2nd-order linear-interpolation deviation bounds along
    // the 13 distinct BCC edge directions when the field provides one.
    let edge_dirs: [Point; 13] = [
        [step[0], 0., 0.],
        [0., step[1], 0.],
        [0., 0., step[2]],
        [0.5 * step[0], 0.5 * step[1], 0.5 * step[2]],
        [-0.5 * step[0], 0.5 * step[1], 0.5 * step[2]],
        [0.5 * step[0], -0.5 * step[1], 0.5 * step[2]],
        [0.5 * step[0], 0.5 * step[1], -0.5 * step[2]],
        [step[0], step[1], 0.],
        [step[0], -step[1], 0.],
        [step[0], 0., step[2]],
        [step[0], 0., -step[2]],
        [0., step[1], step[2]],
        [0., step[1], -step[2]],
    ];
    let dev_bounds: [Option<f64>; 13] = edge_dirs.map(|d| {
        g.field
            .edge_deviation_bound(d)
            .filter(|b| b.is_finite() && *b >= 0.)
            .map(|b| (b / g.scale) * (1. + 1e-12) + 1e-14)
    });
    let steepest = if let Some(l) = bound {
        0.5 * l / g.scale
    } else if dev_bounds.iter().all(Option::is_some) {
        f64::INFINITY
    } else {
        let mut steepest: f64 = 0.;
        for_each_bcc_edge(&points, g, step, |[a, b], _, len| {
            let slope = (values[a] - values[b]).abs() / len;
            if slope.is_finite() {
                steepest = steepest.max(slope);
            }
            Ok(())
        })?;
        steepest
    };
    let mut hidden: Vec<([usize; 2], Point, f64)> = Vec::new();
    let mut edges: Vec<[usize; 2]> = Vec::new();
    let mut samples: Vec<Point> = Vec::new();
    let flush_batch = |edges: &mut Vec<[usize; 2]>,
                       samples: &mut Vec<Point>,
                       values: &[f64],
                       hidden: &mut Vec<([usize; 2], Point, f64)>|
     -> Result<(), String> {
        if samples.is_empty() {
            return Ok(());
        }
        g.check()?;
        let sampled = g.values(samples);
        for (i, e) in edges.iter().enumerate() {
            let ends = side(values[e[0]]);
            let deepest = (0..GAP_SAMPLES)
                .map(|k| i * GAP_SAMPLES + k)
                .filter(|&k| side(sampled[k]) != 0 && side(sampled[k]) != ends)
                .max_by(|&a, &b| {
                    residual(sampled[a])
                        .abs()
                        .total_cmp(&residual(sampled[b]).abs())
                });
            if let Some(k) = deepest {
                hidden.push((*e, samples[k], sampled[k]));
            }
        }
        edges.clear();
        samples.clear();
        Ok(())
    };
    let mut probed_edges = 0usize;
    for_each_bcc_edge(&points, g, step, |[a, b], dir, len| {
        if side(values[a]) == 0 || side(values[a]) != side(values[b]) {
            return Ok(());
        }
        let nearest = residual(values[a]).abs().min(residual(values[b]).abs());
        if let Some(dev) = dev_bounds[dir]
            && nearest > dev
        {
            return Ok(());
        }
        if (bound.is_some() || values[a] != values[b]) && nearest > steepest * len {
            return Ok(());
        }
        let (p, q) = (points[a], points[b]);
        edges.push([a, b]);
        probed_edges += 1;
        for k in 1..=GAP_SAMPLES {
            let w = k as f64 / (GAP_SAMPLES + 1) as f64;
            samples.push(std::array::from_fn(|c| p[c] + w * (q[c] - p[c])));
        }
        if samples.len() >= 4096 {
            flush_batch(&mut edges, &mut samples, &values, &mut hidden)?;
        }
        Ok(())
    })?;
    flush_batch(&mut edges, &mut samples, &values, &mut hidden)?;
    profile.count("probed_edges_pass1", probed_edges);
    let hidden: Vec<_> = if hidden.is_empty() {
        Vec::new()
    } else {
        let at: Vec<Point> = hidden.iter().map(|h| h.1).collect();
        let gradients = g.gradients(&at);
        let mut filtered: Vec<_> = hidden
            .into_iter()
            .zip(gradients)
            .filter(|((_, _, v), gradient)| {
                wall_distance(residual(*v), *gradient, [false; 3])
                    > GAP_DEPTH * o.geometry_tolerance
            })
            .map(|(h, _)| h)
            .collect();
        // Match the original ascending `(a, b)` traversal order when applying splits.
        filtered.sort_unstable_by_key(|h| h.0);
        filtered
    };
    profile.mark("pass1_direct_scan");
    if hidden.is_empty() {
        return Ok(GapResolution::Unchanged { points, values });
    }

    // Only materialize the full BCC mesh and incidence when a gap is discovered.
    let mut tets = build_bcc_tets(&points, g)?;
    let mut incident = vec![Vec::new(); points.len()];
    for (t, tet) in tets.iter().enumerate() {
        if t % (1 << 16) == 0 {
            g.check()?;
        }
        for &v in tet {
            incident[v].push(t);
        }
    }
    let lattice = tets.len();
    let mut splits = 0;
    let apply_splits = |hidden: Vec<([usize; 2], Point, f64)>,
                        points: &mut Vec<Point>,
                        values: &mut Vec<f64>,
                        tets: &mut Vec<crate::Tet>,
                        incident: &mut Vec<Vec<usize>>,
                        splits: &mut usize| {
        for (e, p, v) in hidden {
            let m = points.len();
            points.push(p);
            values.push(v);
            incident.push(Vec::new());
            let shell: Vec<usize> = incident[e[0]]
                .iter()
                .copied()
                .filter(|&t| tets[t].contains(&e[1]))
                .collect();
            for t in shell {
                let old = tets[t];
                let twin = tets.len();
                tets[t] = old.map(|v| if v == e[0] { m } else { v });
                tets.push(old.map(|v| if v == e[1] { m } else { v }));
                incident[e[0]].retain(|&i| i != t);
                incident[e[0]].push(twin);
                incident[m].extend([t, twin]);
                for v in old {
                    if v != e[0] && v != e[1] {
                        incident[v].push(twin);
                    }
                }
            }
            *splits += 1;
        }
    };
    apply_splits(
        hidden,
        &mut points,
        &mut values,
        &mut tets,
        &mut incident,
        &mut splits,
    );
    if tets.len() - lattice > o.max_tetrahedra {
        return Err("resolving narrow gaps exceeds max_tetrahedra".into());
    }

    // Second pass on the split mesh.
    {
        g.check()?;
        let neighbours =
            |a: usize, incident: &[Vec<usize>], tets: &[crate::Tet], near: &mut Vec<usize>| {
                near.clear();
                for b in incident[a].iter().flat_map(|&t| tets[t]) {
                    if b > a && !near.contains(&b) {
                        near.push(b);
                    }
                }
                near.sort_unstable();
            };
        let mut near = Vec::new();
        let steepest = if let Some(l) = bound {
            0.5 * l / g.scale
        } else {
            let mut steepest: f64 = 0.;
            for (t, tet) in tets.iter().enumerate() {
                if t % 4096 == 0 {
                    g.check()?;
                }
                for [i, j] in [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]] {
                    let (a, b) = (tet[i], tet[j]);
                    let slope = (values[a] - values[b]).abs() / norm(sub(points[a], points[b]));
                    if slope.is_finite() {
                        steepest = steepest.max(slope);
                    }
                }
            }
            steepest
        };
        let mut hidden: Vec<([usize; 2], Point, f64)> = Vec::new();
        for a in 0..points.len() {
            if a % POLL == 0 {
                g.check()?;
            }
            neighbours(a, &incident, &tets, &mut near);
            for &b in &near {
                if side(values[a]) == 0 || side(values[a]) != side(values[b]) {
                    continue;
                }
                let (p, q) = (points[a], points[b]);
                let nearest = residual(values[a]).abs().min(residual(values[b]).abs());
                let delta = sub(q, p);
                if let Some(dev) = g
                    .field
                    .edge_deviation_bound(delta)
                    .filter(|d| d.is_finite() && *d >= 0.)
                    && nearest > (dev / g.scale) * (1. + 1e-12) + 1e-14
                {
                    continue;
                }
                if (bound.is_some() || values[a] != values[b]) && nearest > steepest * norm(delta) {
                    continue;
                }
                edges.push([a, b]);
                for k in 1..=GAP_SAMPLES {
                    let w = k as f64 / (GAP_SAMPLES + 1) as f64;
                    samples.push(std::array::from_fn(|c| p[c] + w * (q[c] - p[c])));
                }
            }
            if samples.len() >= 4096 {
                flush_batch(&mut edges, &mut samples, &values, &mut hidden)?;
            }
        }
        flush_batch(&mut edges, &mut samples, &values, &mut hidden)?;
        if !hidden.is_empty() {
            let at: Vec<Point> = hidden.iter().map(|h| h.1).collect();
            let gradients = g.gradients(&at);
            let hidden: Vec<_> = hidden
                .into_iter()
                .zip(gradients)
                .filter(|((_, _, v), gradient)| {
                    wall_distance(residual(*v), *gradient, [false; 3])
                        > GAP_DEPTH * o.geometry_tolerance
                })
                .map(|(h, _)| h)
                .collect();
            apply_splits(
                hidden,
                &mut points,
                &mut values,
                &mut tets,
                &mut incident,
                &mut splits,
            );
            if tets.len() - lattice > o.max_tetrahedra {
                return Err("resolving narrow gaps exceeds max_tetrahedra".into());
            }
        }
    }
    Ok(GapResolution::Refined {
        points,
        tetrahedra: tets,
        splits,
    })
}

fn validate_background<F: ScalarField>(
    background: Background<'_>,
    g: &Context<F>,
) -> Result<(), String> {
    let o = g.options;
    if background.points.is_empty()
        || background.tetrahedra.is_empty()
        || background.points.len() > o.max_tetrahedra
        || background.tetrahedra.len() > o.max_tetrahedra
    {
        return Err("background arrays must be nonempty and within the declared budget".into());
    }
    if background.points.iter().any(|p| {
        p.iter()
            .enumerate()
            .any(|(a, x)| !x.is_finite() || *x < o.bounds[0][a] || *x > o.bounds[1][a])
    }) {
        return Err("background point lies outside the finite physical box".into());
    }
    let mut used = vec![false; background.points.len()];
    let mut volume = 0.;
    for (index, tet) in background.tetrahedra.iter().enumerate() {
        if index % 256 == 0 {
            g.check()?;
        }
        if tet.iter().any(|&i| i >= background.points.len()) {
            return Err("background tetrahedron has an invalid node index".into());
        }
        let det = determinant(tet.map(|i| background.points[i]));
        if !det.is_finite() || det <= 0. {
            return Err("background tetrahedra must be positively oriented".into());
        }
        volume += det / 6.;
        for &i in tet {
            used[i] = true;
        }
    }
    if used.contains(&false) {
        return Err("background contains unused nodes".into());
    }
    let expected = (0..3)
        .map(|a| o.bounds[1][a] - o.bounds[0][a])
        .product::<f64>();
    if (volume - expected).abs() > expected * 1e-10 {
        return Err("background volume does not cover the physical box".into());
    }
    let surface = crate::boundary(background.tetrahedra)?;
    if surface.iter().any(|f| {
        !(0..3).any(|a| {
            (0..2).any(|side| {
                f.iter()
                    .all(|&i| background.points[i][a] == o.bounds[side][a])
            })
        })
    }) {
        return Err("background has a boundary facet away from the physical box caps".into());
    }
    periodic_pairs(background.points, &surface, o.bounds, o.periodic)?;
    Ok(())
}

fn build<F: ScalarField>(
    g: &Context<F>,
    initial_lattice: Option<(&[Point], &[f64])>,
) -> Result<Output, String> {
    let o = g.options;
    if let Some(fields) = g.constraints {
        let seed = intersection::generate(
            fields,
            |p| p,
            Options {
                adapt: None,
                geometry_tolerance: 0.,
                minimum_quality: 0.,
                ..o
            },
        )?;
        let mut mesh = seed.mesh;
        if mesh.tets.is_empty() {
            return finish(mesh, g);
        }
        let (stats, constraints) = crate::tet_adapt::adapt_with_constraints(
            &mut mesh,
            g,
            0.,
            o.periodic,
            &o.adapt.expect("validated retained adaptation"),
            o.max_tetrahedra,
            o.optimize_passes,
            Some(&seed.constraints),
        )?;
        let mut output = finish_with_constraints(mesh, g, constraints.as_deref())?;
        output.diagnostics.adapt = Some(stats);
        output.diagnostics.reverted_snap_vertices = seed.quality.reverted_snap_vertices;
        return Ok(output);
    }
    if let Some(planes) = g.halfspaces {
        struct Affine<'a, F: ScalarField> {
            plane: [f64; 4],
            context: &'a Context<'a, F>,
        }
        impl<F: ScalarField> ScalarField for Affine<'_, F> {
            fn value(&self, p: Point) -> f64 {
                dot([self.plane[0], self.plane[1], self.plane[2]], p) + self.plane[3]
            }
            fn gradient(&self, _: Point) -> Option<Point> {
                Some([self.plane[0], self.plane[1], self.plane[2]])
            }
            fn check(&self) -> Result<(), String> {
                self.context.check()
            }
        }
        let fields: Vec<_> = planes
            .iter()
            .map(|&plane| Affine { plane, context: g })
            .collect();
        let references: Vec<&dyn ScalarField> =
            fields.iter().map(|f| f as &dyn ScalarField).collect();
        let permuting = planes
            .iter()
            .any(|p| (0..3).any(|a| o.periodic[a] && p[a] != 0.));
        let seed_options = Options {
            periodic: if permuting { [false; 3] } else { o.periodic },
            optimize_passes: if permuting { 0 } else { o.optimize_passes },
            adapt: None,
            geometry_tolerance: 0.,
            minimum_quality: 0.,
            ..o
        };
        let seed = if let Some(regions) = g.halfspace_regions {
            intersection::generate_union(&references, regions, seed_options)?
        } else {
            intersection::generate(&references, |p| p, seed_options)?
        };
        if permuting {
            periodic_pairs(&seed.mesh.points, &seed.mesh.surface, o.bounds, o.periodic)?;
        }
        let reverted_snap_vertices = seed.quality.reverted_snap_vertices;
        let mut mesh = seed.mesh;
        if mesh.tets.is_empty() || o.adapt.is_none() {
            let mut output = finish(mesh, g)?;
            output.diagnostics.reverted_snap_vertices = reverted_snap_vertices;
            return Ok(output);
        }
        let stats = crate::tet_adapt::adapt_with_polish(
            &mut mesh,
            g,
            0.,
            o.periodic,
            &o.adapt.expect("validated feature adaptation"),
            o.max_tetrahedra,
            o.optimize_passes,
            None,
        )?;
        let mut output = finish(mesh, g)?;
        output.diagnostics.reverted_snap_vertices = reverted_snap_vertices;
        output.diagnostics.adapt = Some(stats);
        return Ok(output);
    }
    let mut cpu_profile = crate::profile::Profile::new("implicit");
    let [nx, ny, nz] = o.cells;
    let [lo, hi] = o.bounds;
    let step: Point = std::array::from_fn(|a| (hi[a] - lo[a]) / o.cells[a] as f64);
    let h = step.into_iter().fold(f64::INFINITY, f64::min);
    let threshold = g.threshold();
    let mut b = crate::Builder {
        geometry: g,
        points: Vec::new(),
        values: Vec::new(),
        edges: FastMap::default(),
        presolved_edges: FastMap::default(),
        threshold,
    };
    if let Some((cached_points, cached_values)) = initial_lattice {
        b.points.extend_from_slice(cached_points);
        b.values.extend_from_slice(cached_values);
    } else {
        if let Some(background) = g.background {
            for &p in background.points {
                b.add(p, 0.);
            }
        } else {
            for z in 0..=nz {
                for y in 0..=ny {
                    for x in 0..=nx {
                        let ijk = [x, y, z];
                        let p = std::array::from_fn(|a| {
                            if ijk[a] == o.cells[a] {
                                hi[a]
                            } else {
                                lo[a] + ijk[a] as f64 * step[a]
                            }
                        });
                        b.add(p, 0.);
                    }
                }
            }
            for z in 0..nz {
                g.check()?;
                for y in 0..ny {
                    for x in 0..nx {
                        let p =
                            std::array::from_fn(|a| lo[a] + ([x, y, z][a] as f64 + 0.5) * step[a]);
                        b.add(p, 0.);
                    }
                }
            }
        }
        for (points, values) in b.points.chunks(4096).zip(b.values.chunks_mut(4096)) {
            g.check()?;
            let canonical: Vec<_> = points.iter().map(|&p| g.canonical(p)).collect();
            let sampled = g.workers.values(g.field, &canonical);
            if sampled.len() != values.len() {
                return Err("field batch has wrong length".into());
            }
            for (target, value) in values.iter_mut().zip(sampled) {
                *target = g.checked((value - g.center) / g.scale);
            }
            if g.invalid.load(Ordering::Relaxed) {
                return Err("nonfinite field batch".into());
            }
        }
    }
    let original_points = b.points.clone();
    let original_values = b.values.clone();
    cpu_profile.mark("lattice_eval");
    if o.snap > 0. && g.batched() {
        snap_batch(&mut b.points, &mut b.values, g, threshold, o.snap * h)?;
    } else if o.snap > 0. {
        let max_snap = o.snap * h;
        let snap_one = |original: Point, value: f64| -> Option<(Point, f64)> {
            let level = g.level(value, threshold);
            let locked = g.locked(original);
            let mut grad = g.gradient(original);
            for (a, component) in grad.iter_mut().enumerate() {
                if locked[a] {
                    *component = 0.;
                }
            }
            let gnorm = norm(grad);
            if gnorm < 1e-12 || (value - level).abs() / gnorm > max_snap {
                return None;
            }
            let mut p = original;
            // Iteration 0 reuses the initial lattice value and gradient.
            let g2_0 = dot(grad, grad);
            if g2_0 >= 1e-20 {
                let f0 = value - level;
                p = std::array::from_fn(|a| p[a] - f0 * grad[a] / g2_0);
                for _ in 1..8 {
                    let (raw, mut grad) = g.value_and_gradient(p);
                    let f = raw - level;
                    for (a, component) in grad.iter_mut().enumerate() {
                        if locked[a] {
                            *component = 0.;
                        }
                    }
                    let g2 = dot(grad, grad);
                    if g2 < 1e-20 {
                        break;
                    }
                    p = std::array::from_fn(|a| p[a] - f * grad[a] / g2);
                }
            }
            (g.contains(p)
                && norm(sub(p, original)) <= max_snap
                && (g.value(p) - level).abs() < 1e-11)
                .then_some((p, level))
        };
        if g.workers.limit > 1
            && g.field.parallel_batches()
            && let Ok(Some(pool)) = g.workers.pool()
        {
            g.check()?;
            let snapped: Vec<Option<(Point, f64)>> = pool.install(|| {
                original_points
                    .par_iter()
                    .zip(original_values.par_iter())
                    .map(|(&p, &v)| snap_one(p, v))
                    .collect()
            });
            for (i, moved) in snapped.into_iter().enumerate() {
                if let Some((p, v)) = moved {
                    b.points[i] = p;
                    b.values[i] = v;
                }
            }
            g.check()?;
        } else {
            for i in 0..b.points.len() {
                if i % 256 == 0 {
                    g.check()?;
                }
                if let Some((p, v)) = snap_one(original_points[i], original_values[i]) {
                    b.points[i] = p;
                    b.values[i] = v;
                }
            }
        }
    }
    share_snapped_images(&mut b.points, &mut b.values, &original_points, g);
    // A grazing cut may snap if another neighbour still
    // witnesses that side. Never erase the last sample of a slot or film.
    let mut reverted_snap_vertices = 0;
    if o.snap > 0.
        && g.gaps_resolved
        && let Some(background) = g.background
    {
        let start = (nx + 1) * (ny + 1) * (nz + 1) + nx * ny * nz;
        let side = |v| gap_side(v, g.band(), threshold);
        let mut supported = vec![false; original_points.len() - start];
        for (index, tet) in background.tetrahedra.iter().enumerate() {
            if index % 4096 == 0 {
                g.check()?;
            }
            for &i in tet {
                if i >= start
                    && tet
                        .iter()
                        .any(|&j| j != i && side(b.values[j]) == side(original_values[i]))
                {
                    supported[i - start] = true;
                }
            }
        }
        let mut undo = std::collections::BTreeSet::new();
        for (i, &has_support) in (start..).zip(&supported) {
            if !has_support {
                undo.insert(g.lattice_key(original_points[i]));
            }
        }
        for i in start..original_points.len() {
            if undo.contains(&g.lattice_key(original_points[i]))
                && b.values[i] != original_values[i]
            {
                b.points[i] = original_points[i];
                b.values[i] = original_values[i];
                reverted_snap_vertices += 1;
            }
        }
    }
    cpu_profile.mark("snapping");
    let mut mesh = None;
    for topology_attempt in 0..8 {
        b.points.truncate(original_points.len());
        b.values.truncate(original_values.len());
        b.edges.clear();
        b.presolved_edges.clear();
        let (candidate, sources) = if let Some(background) = g.background {
            reverted_snap_vertices += restore_background_snaps(
                &mut b,
                g,
                background,
                &original_values,
                topology_attempt,
            )?;
            clip_background(&mut b, g, background)?
        } else {
            clip_lattice(&mut b, g)?
        };
        g.check()?;
        let mut bad = nonmanifold_vertices(&candidate.surface, candidate.points.len());
        // A cap triangle whose three nodes all snapped onto the wall takes its
        // side from the off-face apex, which differs between periodic images.
        bad.extend(unmatched_cap_vertices(
            &candidate.points,
            &candidate.surface,
            o.bounds,
            o.periodic,
        ));
        // A tiny sampled component can disappear entirely if every interior
        // sample snaps onto its wall. Surface manifold tests cannot see an
        // absent component. Restore discarded interior samples before accepting.
        let mut represented = vec![false; original_points.len()];
        for &source in &sources {
            if source < represented.len() {
                represented[source] = true;
            }
        }
        let lost: Vec<_> = (0..original_points.len())
            .filter(|&i| {
                !represented[i]
                    && (if g.band() {
                        original_values[i].abs() - threshold
                    } else {
                        original_values[i]
                    }) < -1e-12
                    && (b.points[i] != original_points[i] || b.values[i] != original_values[i])
            })
            .collect();
        if bad.is_empty() && lost.is_empty() {
            mesh = Some(candidate);
            break;
        }
        let mut undo = std::collections::BTreeSet::new();
        for i in lost {
            undo.insert(g.lattice_key(original_points[i]));
        }
        for v in bad {
            let i = sources[v];
            if i < original_points.len()
                && (b.points[i] != original_points[i] || b.values[i] != original_values[i])
            {
                undo.insert(g.lattice_key(original_points[i]));
            }
        }
        if undo.is_empty() {
            return Err(
                "solid boundary is not a closed two-manifold at its edges or vertices".into(),
            );
        }
        // Roll back all periodic copies together, before recomputing shared cuts.
        for i in 0..original_points.len() {
            if undo.contains(&g.lattice_key(original_points[i]))
                && (b.points[i] != original_points[i] || b.values[i] != original_values[i])
            {
                reverted_snap_vertices += 1;
                b.points[i] = original_points[i];
                b.values[i] = original_values[i];
            }
        }
    }
    let mut mesh =
        mesh.ok_or("safe snapping could not resolve boundary topology in eight rounds")?;
    observe_linear(g, "clipped", &mesh);
    drop(b);
    drop(original_points);
    drop(original_values);
    cpu_profile.mark("clip_lattice");
    if mesh.tets.is_empty() {
        return finish(mesh, g);
    }
    let removed_bridging_elements = if g.gaps_resolved {
        0
    } else {
        remove_bridging_elements(&mut mesh, g, h)?
    };
    if let Some(adapt) = o.adapt {
        let mut stats = crate::tet_adapt::adapt(
            &mut mesh,
            g,
            threshold,
            o.periodic,
            &adapt,
            o.max_tetrahedra,
        )?;
        observe_linear(g, "adapted", &mesh);
        crate::optimize::optimize_for(
            &mut mesh,
            threshold,
            h,
            o.optimize_passes,
            3.,
            g.workers,
            None,
            g,
        )?;
        observe_linear(g, "optimized", &mesh);
        if o.optimize_passes > 0 {
            // Quality improvement can make a blocked wall insertion feasible.
            // Close geometry after that pass without repeating size adaptation.
            let closing = crate::tet_adapt::adapt(
                &mut mesh,
                g,
                threshold,
                o.periodic,
                &crate::tet_adapt::Options {
                    iterations: 0,
                    ..adapt
                },
                o.max_tetrahedra,
            )?;
            observe_linear(g, "geometry-closed", &mesh);
            stats.splits += closing.splits;
            stats.collapses += closing.collapses;
            stats.swaps += closing.swaps;
            stats.moves += closing.moves;
            stats.error_splits += closing.error_splits;
            stats.maximum_error = closing.maximum_error;
            for (total, elapsed) in stats.seconds.iter_mut().zip(closing.seconds) {
                *total += elapsed;
            }
        }
        // Adaptation has no operator for an element pinned between the wall
        // and a box plane: its result goes through the sliver recovery of
        // the lattice path, kept only if the geometry gate accepts it.
        let mut output = close(mesh, g, threshold, h, false)?;
        output.diagnostics.removed_bridging_elements = removed_bridging_elements;
        output.diagnostics.reverted_snap_vertices = reverted_snap_vertices;
        output.diagnostics.adapt = Some(stats);
        return Ok(output);
    }
    crate::optimize::optimize_for(
        &mut mesh,
        threshold,
        h,
        o.optimize_passes,
        3.,
        g.workers,
        None,
        g,
    )?;
    observe_linear(g, "optimized", &mesh);
    crate::adaptive::refine_for(
        &mut mesh,
        threshold,
        WORKING_TOLERANCE * o.geometry_tolerance,
        o.max_tetrahedra,
        g,
    )?;
    observe_linear(g, "geometry-refined", &mesh);
    crate::optimize::optimize_for(
        &mut mesh,
        threshold,
        h,
        o.optimize_passes,
        3.,
        g.workers,
        None,
        g,
    )?;
    let mut output = close(mesh, g, threshold, h, true)?;
    output.diagnostics.removed_bridging_elements = removed_bridging_elements;
    output.diagnostics.reverted_snap_vertices = reverted_snap_vertices;
    Ok(output)
}

/// The stages both routes end with: quality recovery, interior refinement,
/// volume balancing and the final checks.
fn close<F: ScalarField>(
    mesh: Mesh,
    g: &Context<F>,
    threshold: f64,
    h: f64,
    keep_failed: bool,
) -> Result<Output, String> {
    let o = g.options;
    let (mesh, defeaturing_moves) = recover_within_gate(mesh, g, threshold, h, keep_failed)?;
    let (mut mesh, improved_elements) = improve_shapes(mesh, g, threshold, h)?;
    let inserted_interior_nodes = crate::adaptive::refine_interior(
        &mut mesh,
        o.interior_refine_nodes,
        o.minimum_quality.max(0.1),
        o.max_tetrahedra,
        g,
    )?;
    let mut close_profile = crate::profile::Profile::new("close");
    let (balanced_wall_vertices, measured) = balance_volume(&mut mesh, g)?;
    close_profile.mark("balance_volume");
    let mut output = check(mesh, g, None, true, &measured)?;
    close_profile.mark("final_check");
    output.diagnostics.defeaturing_moves = defeaturing_moves;
    output.diagnostics.improved_elements = improved_elements;
    output.diagnostics.inserted_interior_nodes = inserted_interior_nodes;
    output.diagnostics.balanced_wall_vertices = balanced_wall_vertices;
    Ok(output)
}

fn copy_mesh(mesh: &Mesh) -> Mesh {
    Mesh {
        points: mesh.points.clone(),
        tets: mesh.tets.clone(),
        surface: mesh.surface.clone(),
    }
}

/// Shape the mesher works towards around its worst elements, whatever the
/// floor the caller requires. An MMG quality of 0.1 still allows dihedral
/// angles of a few degrees.
const SHAPE_TARGET: f64 = 0.2;

/// Local remeshing around the elements below `SHAPE_TARGET`, and how many of
/// them it lifted, when the caller requires a quality floor at all. It
/// collapses, splits and swaps without moving the wall, and
/// is kept only when it leaves fewer such elements, a worst element no worse,
/// and a mesh the final gate accepts.
fn improve_shapes<F: ScalarField>(
    mesh: Mesh,
    g: &Context<F>,
    threshold: f64,
    h: f64,
) -> Result<(Mesh, usize), String> {
    let o = g.options;
    // A caller who sets no quality floor gets the mesh as the lattice cut it.
    if o.optimize_passes == 0 || o.minimum_quality <= 0. {
        return Ok((mesh, 0));
    }
    let shapes = |mesh: &Mesh| {
        mesh.tets
            .iter()
            .map(|t| quality(t.map(|i| mesh.points[i])).powf(1.5))
            .fold((0, f64::INFINITY), |(below, worst), q| {
                (below + usize::from(q < SHAPE_TARGET), worst.min(q))
            })
    };
    let (below, worst) = shapes(&mesh);
    if below == 0 {
        return Ok((mesh, 0));
    }
    let mut trial = copy_mesh(&mesh);
    remesh_rounds(&mut trial, g, threshold, h, None, |mesh| {
        shapes(mesh).0 == 0
    })?;
    let (left, lowest) = shapes(&trial);
    if left < below && lowest >= worst && accepted(&trial, g) {
        return Ok((trial, below - left));
    }
    Ok((mesh, 0))
}

/// Rounds of sliver removal and smoothing on `mesh` until `done` or until a
/// round changes nothing, and the number of defeaturing merges they took.
/// `defeature` is how far a merge may move the wall, when it may at all.
fn remesh_rounds<F: ScalarField>(
    mesh: &mut Mesh,
    g: &Context<F>,
    threshold: f64,
    h: f64,
    defeature: Option<crate::tet_adapt::Defeaturing>,
    done: impl Fn(&Mesh) -> bool,
) -> Result<usize, TrialError> {
    let o = g.options;
    let mut merged = 0;
    for _ in 0..6 {
        let (operations, merges) = crate::tet_adapt::remove_slivers(
            mesh,
            g,
            threshold,
            o.periodic,
            h,
            o.geometry_tolerance.min(0.1 * h),
            defeature,
        )?;
        merged += merges;
        if operations == 0 {
            break;
        }
        crate::optimize::optimize_for(
            mesh,
            threshold,
            h,
            o.optimize_passes,
            3.,
            g.workers,
            None,
            g,
        )?;
        if done(mesh) {
            break;
        }
    }
    Ok(merged)
}

/// Remesh around the elements below `minimum_quality`, and return a mesh the
/// final gate accepts with the number of defeaturing moves it took. A mesh
/// that passes the floor is returned unchanged.
///
/// Relocation cannot repair a sliver that needs new connectivity, so the
/// geometry-preserving operations run first. Defeaturing is the last resort:
/// it restarts from the mesh as it came, because those operations can close
/// the room a merge needs, and a defeatured mesh that still fails is not
/// worth its changed geometry.
///
/// A shorter search reach is tried when the gate refuses the result. When no reach
/// passes, `keep_failed` returns the first attempt, whose rejection then
/// names the cause, and otherwise the mesh as it came.
fn recover_within_gate<F: ScalarField>(
    mesh: Mesh,
    g: &Context<F>,
    threshold: f64,
    h: f64,
    keep_failed: bool,
) -> Result<(Mesh, usize), String> {
    let o = g.options;
    let passes = |mesh: &Mesh| {
        mesh.tets
            .iter()
            .all(|t| quality(t.map(|i| mesh.points[i])).powf(1.5) >= o.minimum_quality)
    };
    if o.optimize_passes == 0 || o.minimum_quality <= 0. || passes(&mesh) {
        return Ok((mesh, 0));
    }
    let mut preserved = copy_mesh(&mesh);
    let moves = remesh_rounds(&mut preserved, g, threshold, h, None, passes)?;
    let untouched = moves == 0 && preserved.tets == mesh.tets && preserved.points == mesh.points;
    let repaired = passes(&preserved);
    let mut preserved_accepted = None;
    let mut first = None;
    let recover = |reach: f64, bound_cap_travel: bool| -> Result<_, TrialError> {
        let mut trial = copy_mesh(&mesh);
        let envelope = crate::tet_adapt::Defeaturing {
            reach,
            bound_cap_travel,
        };
        let merged = remesh_rounds(&mut trial, g, threshold, h, Some(envelope), passes)?;
        Ok((trial, merged))
    };
    let measure = |trial: &Mesh| {
        g.optional_trial(
            check(
                copy_mesh(trial),
                g,
                None,
                g.holds_samples(),
                &Measured::default(),
            )
            .map(|output| output.diagnostics),
        )
    };
    for reach in [1., 0.6, 0.3] {
        let mut defeatured = None;
        let limit = (reach * WORKING_TOLERANCE * o.geometry_tolerance).min(0.5 * h);
        if !repaired {
            let (trial, merged) = recover(limit, false)?;
            if merged > 0 && passes(&trial) {
                defeatured = Some((trial, merged));
            }
        }
        match defeatured {
            Some((trial, merged)) => {
                if let Some(original) = measure(&trial)? {
                    // At a grazing cap, several admissible steps can retreat
                    // from the clipped wall while staying near its periodic image.
                    if original.maximum_sampled_coverage_error > o.geometry_tolerance
                        && let Some((bounded, moves)) = g.optional_trial(recover(limit, true))?
                        && let Some(alternate) = measure(&bounded)?
                        && alternate.maximum_sampled_coverage_error <= o.geometry_tolerance
                        && alternate.minimum_mmg_quality >= original.minimum_mmg_quality
                    {
                        return Ok((bounded, moves));
                    }
                    return Ok((trial, merged));
                }
                first.get_or_insert((trial, merged));
            }
            None if untouched => return Ok((mesh, 0)),
            None => {
                if *preserved_accepted.get_or_insert_with(|| accepted(&preserved, g)) {
                    return Ok((preserved, moves));
                }
                if first.is_none() {
                    first = Some((copy_mesh(&preserved), moves));
                }
            }
        }
    }
    Ok(match first {
        Some(attempt) if keep_failed => attempt,
        _ => (mesh, 0),
    })
}

/// Vertices of cap triangles present on only one of two periodic faces.
fn unmatched_cap_vertices(
    points: &[Point],
    surface: &[[usize; 3]],
    bounds: [Point; 2],
    periodic: [bool; 3],
) -> Vec<usize> {
    let [lo, hi] = bounds;
    let mut out = Vec::new();
    for a in (0..3).filter(|&a| periodic[a]) {
        let key = |p: Point| {
            std::array::from_fn::<_, 3, _>(|axis| {
                if axis == a {
                    0
                } else {
                    ((p[axis] - lo[axis]) / (hi[axis] - lo[axis]) * 1e11).round() as i64
                }
            })
        };
        let mut faces = [BTreeMap::new(), BTreeMap::new()];
        for f in surface {
            for (side, &value) in [lo[a], hi[a]].iter().enumerate() {
                if f.iter().all(|&i| points[i][a] == value) {
                    let mut keys = f.map(|i| key(points[i]));
                    keys.sort_unstable();
                    faces[side].insert(keys, *f);
                }
            }
        }
        for side in 0..2 {
            for (k, f) in &faces[side] {
                if !faces[1 - side].contains_key(k) {
                    out.extend(f.iter().copied());
                }
            }
        }
    }
    out
}

fn clip_lattice<F: ScalarField>(
    b: &mut crate::Builder<'_, Context<'_, F>>,
    g: &Context<F>,
) -> Result<(Mesh, Vec<usize>), String> {
    let o = g.options;
    let [nx, ny, nz] = o.cells;
    let [lo, hi] = o.bounds;
    let h = (0..3)
        .map(|a| (hi[a] - lo[a]) / o.cells[a] as f64)
        .fold(f64::INFINITY, f64::min);
    let threshold = g.threshold();
    let center_start = (nx + 1) * (ny + 1) * (nz + 1);
    let id = |x: usize, y: usize, z: usize| x + (nx + 1) * (y + (ny + 1) * z);
    let cube_faces = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [3, 7, 6, 2],
        [0, 4, 7, 3],
        [1, 2, 6, 5],
    ];
    let mut tets = Vec::new();
    let mut pending_tets: Vec<(crate::Tet, bool, f64)> = Vec::new();
    let band = g.band();
    let batched = g.batched();
    let parallel_edges = !batched && g.workers.limit > 1 && g.field.parallel_batches();
    let batch_edges = batched || parallel_edges;
    let batch_limit = 4096.min(g.options.max_tetrahedra.saturating_add(1).max(64));
    for z in 0..nz {
        g.check()?;
        for y in 0..ny {
            for x in 0..nx {
                let corners = [
                    id(x, y, z),
                    id(x + 1, y, z),
                    id(x + 1, y + 1, z),
                    id(x, y + 1, z),
                    id(x, y, z + 1),
                    id(x + 1, y, z + 1),
                    id(x + 1, y + 1, z + 1),
                    id(x, y + 1, z + 1),
                ];
                let c = center_start + x + nx * (y + ny * z);
                // True BCC interior: adjacent cell centers plus one shared
                // face edge form a disphenoid. Boundary pyramids end at the cube.
                for (fi, face) in cube_faces.iter().enumerate() {
                    let face = face.map(|i| corners[i]);
                    let coord = [z, z, y, y, x, x][fi];
                    let positive = fi % 2 == 1;
                    let boundary_face = if positive {
                        coord == [nz, nz, ny, ny, nx, nx][fi] - 1
                    } else {
                        coord == 0
                    };
                    let mut background = [[0usize; 4]; 4];
                    let bg_len;
                    if boundary_face {
                        let mut tris = [[0usize; 3]; 10];
                        bg_len = b.triangulate_stack(&face, &mut tris);
                        for k in 0..bg_len {
                            let tri = tris[k];
                            background[k] = [c, tri[0], tri[1], tri[2]];
                        }
                    } else if positive {
                        let neighbor = c + [nx * ny, nx * ny, nx, nx, 1, 1][fi];
                        bg_len = 4;
                        for j in 0..4 {
                            background[j] = [c, neighbor, face[j], face[(j + 1) % 4]];
                        }
                    } else {
                        continue;
                    }
                    for &tet in &background[..bg_len] {
                        let v0 = b.values[tet[0]];
                        let v1 = b.values[tet[1]];
                        let v2 = b.values[tet[2]];
                        let v3 = b.values[tet[3]];
                        let hi_out = v0 > threshold + 1e-12
                            && v1 > threshold + 1e-12
                            && v2 > threshold + 1e-12
                            && v3 > threshold + 1e-12;
                        let lo_out = band
                            && v0 < -threshold - 1e-12
                            && v1 < -threshold - 1e-12
                            && v2 < -threshold - 1e-12
                            && v3 < -threshold - 1e-12;
                        if hi_out || lo_out {
                            continue;
                        }
                        let hi_in = v0 <= threshold + 1e-12
                            && v1 <= threshold + 1e-12
                            && v2 <= threshold + 1e-12
                            && v3 <= threshold + 1e-12;
                        let lo_in = !band
                            || (v0 >= -threshold - 1e-12
                                && v1 >= -threshold - 1e-12
                                && v2 >= -threshold - 1e-12
                                && v3 >= -threshold - 1e-12);
                        if batch_edges {
                            pending_tets.push((tet, hi_in && lo_in, h));
                            if pending_tets.len() >= batch_limit {
                                flush_pending_tets(
                                    b,
                                    g,
                                    &mut pending_tets,
                                    &mut tets,
                                    threshold,
                                    batched,
                                )?;
                            }
                        } else if hi_in && lo_in {
                            emit_inside_tet(b, g, tet, h, &mut tets)?;
                        } else {
                            clip_background_tet(b, g, tet, h, threshold, &mut tets)?;
                        }
                    }
                }
            }
        }
    }
    if !pending_tets.is_empty() {
        flush_pending_tets(b, g, &mut pending_tets, &mut tets, threshold, batched)?;
    }

    clipped_mesh(b, tets)
}

fn emit_inside_tet<F: ScalarField>(
    b: &crate::Builder<'_, Context<'_, F>>,
    g: &Context<F>,
    tet: crate::Tet,
    h: f64,
    tets: &mut Vec<crate::Tet>,
) -> Result<(), String> {
    if determinant(tet.map(|i| b.points[i])).abs() < h * h * h * 0.01 {
        return Err("snapping degenerated a background tetrahedron".into());
    }
    let anchor_idx = (0..4).min_by_key(|&k| g.rank(b.points[tet[k]])).unwrap();
    let face = match anchor_idx {
        0 => [tet[1], tet[3], tet[2]],
        1 => [tet[0], tet[2], tet[3]],
        2 => [tet[0], tet[3], tet[1]],
        _ => [tet[0], tet[1], tet[2]],
    };
    let pivot = (0..3).min_by_key(|&k| g.rank(b.points[face[k]])).unwrap();
    let mut t = [
        tet[anchor_idx],
        face[pivot],
        face[(pivot + 1) % 3],
        face[(pivot + 2) % 3],
    ];
    let det = determinant(t.map(|i| b.points[i]));
    if det.abs() < h * h * h * 1e-14 {
        return Ok(());
    }
    if det < 0. {
        t.swap(2, 3);
    }
    tets.push(t);
    if tets.len() > g.options.max_tetrahedra {
        return Err("tetrahedron budget exhausted".into());
    }
    Ok(())
}

fn solve_edge_secant<F: ScalarField>(
    pa: Point,
    pb: Point,
    va: f64,
    vb: f64,
    level: f64,
    g: &Context<F>,
) -> Point {
    let (mut lo, mut hi) = (0., 1.);
    let (mut flo, mut fhi) = (va - level, vb - level);
    let mut t = flo / (flo - fhi);
    for _ in 0..40 {
        let p = std::array::from_fn(|k| pa[k] + t * (pb[k] - pa[k]));
        let f = g.value(p) - level;
        if f.abs() < 1e-13 {
            break;
        }
        if f.signum() == flo.signum() {
            lo = t;
            flo = f;
        } else {
            hi = t;
            fhi = f;
        }
        let secant = (lo * fhi - hi * flo) / (fhi - flo);
        t = if secant > lo + 0.05 * (hi - lo) && secant < hi - 0.05 * (hi - lo) {
            secant
        } else {
            (lo + hi) / 2.
        };
    }
    std::array::from_fn(|k| pa[k] + t * (pb[k] - pa[k]))
}

fn flush_pending_tets<F: ScalarField>(
    b: &mut crate::Builder<'_, Context<'_, F>>,
    g: &Context<F>,
    pending_tets: &mut Vec<(crate::Tet, bool, f64)>,
    tets: &mut Vec<crate::Tet>,
    threshold: f64,
    batched: bool,
) -> Result<(), String> {
    let band = g.band();
    // Pre-solve crossing edges for this bounded batch: vector callbacks avoid
    // per-edge FFI round trips, and multicore native fields solve independent
    // secant roots in parallel while preserving exact emission order.
    let mut edge_keys = Vec::new();
    let mut seen = FastMap::<(usize, usize, i8), ()>::default();
    for &(tet, inside, _) in pending_tets.iter() {
        if inside {
            continue;
        }
        for [i, j] in [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]] {
            let (u, v) = (tet[i], tet[j]);
            let (a, c) = if u < v { (u, v) } else { (v, u) };
            let (va, vc) = (b.values[a], b.values[c]);
            for side in if band {
                [1i8, -1i8].as_slice()
            } else {
                [1i8].as_slice()
            } {
                let level = threshold * f64::from(*side);
                if (va - level).abs() < 1e-12 || (vc - level).abs() < 1e-12 {
                    continue;
                }
                let ia = f64::from(*side) * va - threshold <= 1e-12;
                let ic = f64::from(*side) * vc - threshold <= 1e-12;
                if ia != ic {
                    let key = (a, c, *side);
                    if !b.edges.contains_key(&key)
                        && !b.presolved_edges.contains_key(&key)
                        && seen.insert(key, ()).is_none()
                    {
                        edge_keys.push(key);
                    }
                }
            }
        }
    }
    if !edge_keys.is_empty() {
        if !batched && let Ok(Some(pool)) = g.workers.pool() {
            g.check()?;
            let points = &b.points;
            let values = &b.values;
            let solved: Vec<((usize, usize, i8), Point)> = pool.install(|| {
                edge_keys
                    .par_iter()
                    .map(|&key @ (a, c, side)| {
                        let level = threshold * f64::from(side);
                        (
                            key,
                            solve_edge_secant(points[a], points[c], values[a], values[c], level, g),
                        )
                    })
                    .collect()
            });
            for (key, pt) in solved {
                b.presolved_edges.insert(key, pt);
            }
            g.check()?;
        } else {
            struct EdgeState {
                key: (usize, usize, i8),
                pa: Point,
                pb: Point,
                level: f64,
                lo: f64,
                hi: f64,
                flo: f64,
                fhi: f64,
                t: f64,
            }
            let mut states: Vec<EdgeState> = edge_keys
                .into_iter()
                .map(|key @ (a, c, side)| {
                    let level = threshold * f64::from(side);
                    let flo = b.values[a] - level;
                    let fhi = b.values[c] - level;
                    let t = flo / (flo - fhi);
                    EdgeState {
                        key,
                        pa: b.points[a],
                        pb: b.points[c],
                        level,
                        lo: 0.,
                        hi: 1.,
                        flo,
                        fhi,
                        t,
                    }
                })
                .collect();
            let mut active: Vec<usize> = (0..states.len()).collect();
            for _ in 0..40 {
                if active.is_empty() {
                    break;
                }
                g.check()?;
                let mut next = Vec::new();
                for chunk in active.chunks(4096) {
                    let pts: Vec<Point> = chunk
                        .iter()
                        .map(|&idx| {
                            let s = &states[idx];
                            std::array::from_fn(|k| s.pa[k] + s.t * (s.pb[k] - s.pa[k]))
                        })
                        .collect();
                    let vals = g.values(&pts);
                    for (&idx, raw) in chunk.iter().zip(vals) {
                        let s = &mut states[idx];
                        let f = raw - s.level;
                        if f.abs() < 1e-13 {
                            continue;
                        }
                        if f.signum() == s.flo.signum() {
                            s.lo = s.t;
                            s.flo = f;
                        } else {
                            s.hi = s.t;
                            s.fhi = f;
                        }
                        let secant = (s.lo * s.fhi - s.hi * s.flo) / (s.fhi - s.flo);
                        s.t = if secant > s.lo + 0.05 * (s.hi - s.lo)
                            && secant < s.hi - 0.05 * (s.hi - s.lo)
                        {
                            secant
                        } else {
                            (s.lo + s.hi) / 2.
                        };
                        next.push(idx);
                    }
                }
                active = next;
            }
            for s in states {
                let pt = std::array::from_fn(|k| s.pa[k] + s.t * (s.pb[k] - s.pa[k]));
                b.presolved_edges.insert(s.key, pt);
            }
        }
    }
    for (tet, inside, local_h) in pending_tets.drain(..) {
        if inside {
            emit_inside_tet(b, g, tet, local_h, tets)?;
        } else {
            clip_background_tet(b, g, tet, local_h, threshold, tets)?;
        }
    }
    Ok(())
}

fn observe_linear<F: ScalarField>(_g: &Context<F>, _stage: &'static str, _mesh: &Mesh) {
    #[cfg(feature = "experimental-quads")]
    if let Some(observer) = _g.linear_observer {
        observer(_stage, _mesh);
    }
    #[cfg(feature = "experimental-quads")]
    if let Some(background) = _g.background
        && let Some(observer) = background.observer
    {
        observer(BackgroundObservation::Linear {
            stage: _stage,
            mesh: _mesh,
        });
    }
}

// A supplied partition can contain shorter edges than the original BCC grid.
// Keep the same snapping distance and clipping guards, but give invalid moves
// the same periodic restoration opportunity as later topology failures.
fn restore_background_snaps<F: ScalarField>(
    b: &mut crate::Builder<'_, Context<'_, F>>,
    g: &Context<F>,
    background: Background<'_>,
    original_values: &[f64],
    _topology_attempt: usize,
) -> Result<usize, String> {
    let threshold = g.threshold();
    let mut restored_vertices: Vec<usize> = Vec::new();
    let mut reverted = 0;
    for validity_round in 0..=8 {
        let mut bad = Vec::new();
        for (index, &tet) in background.tetrahedra.iter().enumerate() {
            if index % 256 == 0 {
                g.check()?;
            }
            let original = determinant(tet.map(|i| background.points[i]));
            let snapped = determinant(tet.map(|i| b.points[i]));
            let outside = tet.iter().all(|&i| b.values[i] > threshold + 1e-12)
                || (g.band() && tet.iter().all(|&i| b.values[i] < -threshold - 1e-12));
            let local_h = (2. * original).cbrt();
            // These are exactly clip_background's signed check and the active
            // clip_background_tet volume guard. Inactive positive tets are skipped.
            if snapped <= 0. || (!outside && snapped.abs() < local_h * local_h * local_h * 0.01) {
                bad.push(index);
            }
        }
        #[cfg(feature = "experimental-quads")]
        if let Some(observer) = background.observer {
            observer(BackgroundObservation::Snap(BackgroundSnapObservation {
                topology_attempt: _topology_attempt,
                validity_round,
                points: &b.points[..background.points.len()],
                values: &b.values[..background.points.len()],
                original_values,
                bad_tetrahedra: &bad,
                restored_vertices: &restored_vertices,
                threshold,
            }));
        }
        if bad.is_empty() {
            return Ok(reverted);
        }
        if validity_round == 8 {
            break;
        }
        let mut undo = std::collections::BTreeSet::new();
        for index in bad {
            for i in background.tetrahedra[index] {
                if b.points[i] != background.points[i] || b.values[i] != original_values[i] {
                    undo.insert(g.lattice_key(background.points[i]));
                }
            }
        }
        if undo.is_empty() {
            return Err(
                "invalid supplied-background volume has no snapped vertex to restore".into(),
            );
        }
        restored_vertices.clear();
        for (i, &original_value) in original_values.iter().enumerate() {
            if i % 256 == 0 {
                g.check()?;
            }
            if undo.contains(&g.lattice_key(background.points[i]))
                && (b.points[i] != background.points[i] || b.values[i] != original_value)
            {
                b.points[i] = background.points[i];
                b.values[i] = original_value;
                reverted += 1;
                #[cfg(feature = "experimental-quads")]
                if background.observer.is_some() {
                    restored_vertices.push(i);
                }
            }
        }
    }
    Err("safe supplied-background snapping did not restore local volumes in eight rounds".into())
}

fn clip_background<F: ScalarField>(
    b: &mut crate::Builder<'_, Context<'_, F>>,
    g: &Context<F>,
    background: Background<'_>,
) -> Result<(Mesh, Vec<usize>), String> {
    let mut tets = Vec::new();
    let mut pending_tets: Vec<(crate::Tet, bool, f64)> = Vec::new();
    let threshold = g.threshold();
    let band = g.band();
    let batched = g.batched();
    let parallel_edges = !batched && g.workers.limit > 1 && g.field.parallel_batches();
    let batch_edges = batched || parallel_edges;
    let batch_limit = 4096.min(g.options.max_tetrahedra.saturating_add(1).max(64));
    for (index, &tet) in background.tetrahedra.iter().enumerate() {
        if index % 256 == 0 {
            g.check()?;
        }
        // BCC's original determinant is h^3/2. Its h^3*0.01 cutoff therefore
        // keeps two percent of the original signed volume. Added samples can
        // produce smaller healthy tets, so preserve that dimensionless bound.
        let original_determinant = determinant(tet.map(|i| background.points[i]));
        let snapped_determinant = determinant(tet.map(|i| b.points[i]));
        if snapped_determinant <= 0. {
            return Err("snapping inverted a supplied background tetrahedron".into());
        }
        let v0 = b.values[tet[0]];
        let v1 = b.values[tet[1]];
        let v2 = b.values[tet[2]];
        let v3 = b.values[tet[3]];
        let hi_out = v0 > threshold + 1e-12
            && v1 > threshold + 1e-12
            && v2 > threshold + 1e-12
            && v3 > threshold + 1e-12;
        let lo_out = band
            && v0 < -threshold - 1e-12
            && v1 < -threshold - 1e-12
            && v2 < -threshold - 1e-12
            && v3 < -threshold - 1e-12;
        if hi_out || lo_out {
            continue;
        }
        let local_h = (2. * original_determinant).cbrt();
        let hi_in = v0 <= threshold + 1e-12
            && v1 <= threshold + 1e-12
            && v2 <= threshold + 1e-12
            && v3 <= threshold + 1e-12;
        let lo_in = !band
            || (v0 >= -threshold - 1e-12
                && v1 >= -threshold - 1e-12
                && v2 >= -threshold - 1e-12
                && v3 >= -threshold - 1e-12);
        if batch_edges {
            pending_tets.push((tet, hi_in && lo_in, local_h));
            if pending_tets.len() >= batch_limit {
                flush_pending_tets(b, g, &mut pending_tets, &mut tets, threshold, batched)?;
            }
        } else if hi_in && lo_in {
            emit_inside_tet(b, g, tet, local_h, &mut tets)?;
        } else {
            clip_background_tet(b, g, tet, local_h, threshold, &mut tets)?;
        }
    }
    if !pending_tets.is_empty() {
        flush_pending_tets(b, g, &mut pending_tets, &mut tets, threshold, batched)?;
    }
    clipped_mesh(b, tets)
}

fn clip_background_tet<F: ScalarField>(
    b: &mut crate::Builder<'_, Context<'_, F>>,
    g: &Context<F>,
    tet: crate::Tet,
    h: f64,
    threshold: f64,
    tets: &mut Vec<crate::Tet>,
) -> Result<(), String> {
    if tet.iter().all(|&i| b.values[i] > threshold + 1e-12)
        || (g.band() && tet.iter().all(|&i| b.values[i] < -threshold - 1e-12))
    {
        return Ok(());
    }
    if determinant(tet.map(|i| b.points[i])).abs() < h * h * h * 0.01 {
        return Err("snapping degenerated a background tetrahedron".into());
    }
    let faces = crate::ClipFaces::from_tet(tet);
    let faces = b.clip_stack(&faces, 1);
    let faces = if g.band() {
        b.clip_stack(&faces, -1)
    } else {
        faces
    };
    let Some(anchor) = faces
        .as_slice()
        .iter()
        .flat_map(|f| f.as_slice().iter().copied())
        .min_by_key(|&i| g.rank(b.points[i]))
    else {
        return Ok(());
    };
    // Pulling triangulation uses one global ordering, including on
    // shared and periodic faces. It needs no new interior vertices.
    let mut tris = [[0usize; 3]; 10];
    for f in faces.as_slice() {
        let fs = f.as_slice();
        if fs.contains(&anchor) {
            continue;
        }
        let count = b.triangulate_stack(fs, &mut tris);
        for &tri in &tris[..count] {
            let mut t = [anchor, tri[0], tri[1], tri[2]];
            let det = determinant(t.map(|i| b.points[i]));
            if det.abs() < h * h * h * 1e-14 {
                continue;
            }
            if det < 0. {
                t.swap(2, 3);
            }
            tets.push(t);
            if tets.len() > g.options.max_tetrahedra {
                return Err("tetrahedron budget exhausted".into());
            }
        }
    }
    Ok(())
}

fn clipped_mesh<F: ScalarField>(
    b: &crate::Builder<'_, Context<'_, F>>,
    mut tets: Vec<crate::Tet>,
) -> Result<(Mesh, Vec<usize>), String> {
    let mut remap = vec![usize::MAX; b.points.len()];
    let mut points = Vec::new();
    let mut sources = Vec::new();
    for t in &mut tets {
        for i in t {
            if remap[*i] == usize::MAX {
                remap[*i] = points.len();
                points.push(b.points[*i]);
                sources.push(*i);
            }
            *i = remap[*i];
        }
    }
    let surface = crate::boundary_checked(&tets, &|| b.geometry.check())?;
    let mesh = Mesh {
        points,
        tets,
        surface,
    };
    Ok((mesh, sources))
}

fn snap_batch<F: ScalarField>(
    points: &mut [Point],
    values: &mut [f64],
    g: &Context<F>,
    threshold: f64,
    limit: f64,
) -> Result<(), String> {
    for (points, values) in points.chunks_mut(4096).zip(values.chunks_mut(4096)) {
        g.check()?;
        let originals = points.to_vec();
        let levels: Vec<_> = values.iter().map(|&v| g.level(v, threshold)).collect();
        let gradients = g.gradients(points);
        let mut selected = Vec::new();
        for (i, mut grad) in gradients.into_iter().enumerate() {
            for (a, v) in grad.iter_mut().enumerate() {
                if g.locked(originals[i])[a] {
                    *v = 0.;
                }
            }
            if norm(grad) >= 1e-12 && (values[i] - levels[i]).abs() / norm(grad) <= limit {
                selected.push(i);
            }
        }
        let mut active = selected.clone();
        for _ in 0..8 {
            if active.is_empty() {
                break;
            }
            g.check()?;
            let samples: Vec<_> = active.iter().map(|&i| points[i]).collect();
            let (field, gradients) = g.values_and_gradients(&samples);
            let mut next = Vec::new();
            for ((i, value), mut grad) in active.into_iter().zip(field).zip(gradients) {
                for (a, v) in grad.iter_mut().enumerate() {
                    if g.locked(originals[i])[a] {
                        *v = 0.;
                    }
                }
                let g2 = dot(grad, grad);
                if g2 < 1e-20 {
                    continue;
                }
                points[i] =
                    std::array::from_fn(|a| points[i][a] - (value - levels[i]) * grad[a] / g2);
                next.push(i);
            }
            active = next;
        }
        let samples: Vec<_> = selected.iter().map(|&i| points[i]).collect();
        for (i, v) in selected.into_iter().zip(g.values(&samples)) {
            if g.contains(points[i])
                && norm(sub(points[i], originals[i])) <= limit
                && (v - levels[i]).abs() < 1e-11
            {
                values[i] = levels[i];
            } else {
                points[i] = originals[i];
            }
        }
    }
    g.check()
}

/// Distance from each sample to the boundary of the solid inside the box.
///
/// A sample held in a box plane is measured within that plane, because the
/// wall can pass closer outside the box, where it bounds nothing. The free
/// distance holds instead when it is shorter and either the walk ends inside
/// the box, on that same wall, or the sample is in the solid: the solid then
/// passes the box plane by no more than that distance, so a strip of it
/// thinner than the tolerance along a box face counts as close to the wall,
/// however far its outline lies within the face.
fn clipped_wall_distances<F: ScalarField>(
    g: &Context<F>,
    samples: &[(Point, [bool; 3])],
) -> Result<Vec<f64>, String> {
    g.gate_distances(samples, g.threshold(), g.options.geometry_tolerance)
}

/// Evaluate `facet_samples` across `facets`, deduplicating shared vertices and
/// shared edge midpoints while computing the exact same `facet_distance` per facet.
fn measure_facets_dedup<F: ScalarField>(
    points: &[Point],
    facets: &[[usize; 3]],
    g: &Context<F>,
    in_plane: bool,
    mut observe: impl FnMut(usize, f64, Point),
) -> Result<(), String> {
    if facets.is_empty() {
        return Ok(());
    }
    let [lo, hi] = g.bounds();
    let lock_pt = |p: Point| -> [bool; 3] {
        std::array::from_fn(|a| in_plane && (p[a] == lo[a] || p[a] == hi[a]))
    };
    let lock_edge = |p: Point, q: Point| -> [bool; 3] {
        std::array::from_fn(|a| {
            in_plane && ((p[a] == lo[a] && q[a] == lo[a]) || (p[a] == hi[a] && q[a] == hi[a]))
        })
    };
    let mut samples: Vec<(Point, [bool; 3])> = Vec::with_capacity(facets.len() * 3);
    let mut vert_slot = FastMap::<usize, usize>::default();
    let mut edge_slot = FastMap::<[usize; 2], usize>::default();
    let mut refs: Vec<[usize; FACET_SAMPLES]> = Vec::with_capacity(facets.len());
    for &f in facets {
        let mut idx = [0usize; FACET_SAMPLES];
        for k in 0..3 {
            let v = f[k];
            idx[k] = *vert_slot.entry(v).or_insert_with(|| {
                let s = samples.len();
                samples.push((points[v], lock_pt(points[v])));
                s
            });
        }
        let p = f.map(|i| points[i]);
        idx[3] = samples.len();
        samples.push((
            std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.),
            [false; 3],
        ));
        for (slot, (i, j)) in [(4, (0, 1)), (5, (1, 2)), (6, (2, 0))] {
            let key = [f[i].min(f[j]), f[i].max(f[j])];
            idx[slot] = *edge_slot.entry(key).or_insert_with(|| {
                let s = samples.len();
                let (pa, pb) = (points[key[0]], points[key[1]]);
                samples.push((
                    std::array::from_fn(|a| (pa[a] + pb[a]) / 2.),
                    lock_edge(pa, pb),
                ));
                s
            });
        }
        refs.push(idx);
    }
    let mut estimates = Vec::with_capacity(samples.len());
    for chunk in samples.chunks(4096) {
        g.check()?;
        estimates.extend(clipped_wall_distances(g, chunk)?);
    }
    for (fi, (&f, idx)) in facets.iter().zip(refs).enumerate() {
        let d = [
            estimates[idx[0]],
            estimates[idx[1]],
            estimates[idx[2]],
            estimates[idx[3]],
            estimates[idx[4]],
            estimates[idx[5]],
            estimates[idx[6]],
        ];
        let (distance, at) = facet_distance(f.map(|i| points[i]), &d);
        observe(fi, distance, at);
    }
    g.check()
}

/// Wall distances of surface facets as the final checks measure them, with
/// the coordinates they were measured at. A facet none of whose vertices has
/// moved since needs no second measure.
#[derive(Default)]
struct Measured {
    points: Vec<Point>,
    /// By surface facet: the distance and where it is reached.
    facets: Vec<Option<(f64, Point)>>,
}
impl Measured {
    fn of(&self, mesh: &Mesh, facet: usize) -> Option<(f64, Point)> {
        if self.points.len() != mesh.points.len() || self.facets.len() != mesh.surface.len() {
            return None;
        }
        mesh.surface[facet]
            .iter()
            .all(|&v| self.points[v] == mesh.points[v])
            .then_some(self.facets[facet])
            .flatten()
    }
}

/// Move wall vertices along the wall normal so that the flat facets enclose
/// the volume of the curved solid, and return how many moved.
///
/// With every vertex on the wall, a facet lies wholly on the inner side of a
/// convex wall: the mesh loses volume in proportion to its chord error, and
/// its whole geometry error sits on one side. The mean offset of a facet from
/// the wall is the mean of its three edge-midpoint offsets, exactly so for a
/// quadratic wall. Each vertex moves by the area-weighted mean over its
/// facets, which restores the volume to first order and spreads the error on
/// both sides of the wall. Quadratic elements follow the wall themselves.
fn balance_volume<F: ScalarField>(
    mesh: &mut Mesh,
    g: &Context<F>,
) -> Result<(usize, Measured), String> {
    balance_volume_trial(mesh, g, false)
}

fn balance_volume_trial<F: ScalarField>(
    mesh: &mut Mesh,
    g: &Context<F>,
    hold_cap_images: bool,
) -> Result<(usize, Measured), String> {
    let o = g.options;
    if o.order != 1 || g.constraints.is_some() || g.halfspaces.is_some() {
        return Ok((0, Measured::default()));
    }
    let [lo, hi] = o.bounds;
    let on_plane = |p: Point, a: usize| p[a] == lo[a] || p[a] == hi[a];
    let (wall_index, wall): (Vec<usize>, Vec<[usize; 3]>) = mesh
        .surface
        .iter()
        .copied()
        .enumerate()
        .filter(|(_, f)| !g.cap(f.map(|i| mesh.points[i])))
        .unzip();
    let mut edges = FastMap::<[usize; 2], usize>::default();
    let mut samples = Vec::new();
    for f in &wall {
        for [i, j] in [[0, 1], [1, 2], [2, 0]] {
            let e = [f[i].min(f[j]), f[i].max(f[j])];
            edges.entry(e).or_insert_with(|| {
                let (p, q) = (mesh.points[e[0]], mesh.points[e[1]]);
                // As the geometry gate measures it.
                let locked =
                    std::array::from_fn(|a| o.adapt.is_some() && p[a] == q[a] && on_plane(p, a));
                samples.push((std::array::from_fn(|a| 0.5 * (p[a] + q[a])), locked));
                samples.len() - 1
            });
        }
    }
    let mut offset = Vec::with_capacity(samples.len());
    for chunk in samples.chunks(4096) {
        g.check()?;
        let (distances, vals) =
            g.gate_distances_with_values(chunk, g.threshold(), g.options.geometry_tolerance)?;
        // Positive where the wall lies outside the facet.
        offset.extend(vals.into_iter().zip(distances).map(|(v, d)| {
            let residual = if g.band() { v.abs() - g.threshold() } else { v };
            if d.is_finite() {
                -residual.signum() * d
            } else {
                0.
            }
        }));
    }
    let mut weighted = vec![0.; mesh.points.len()];
    let mut area = vec![0.; mesh.points.len()];
    for f in &wall {
        let p = f.map(|i| mesh.points[i]);
        let a = 0.5 * norm(crate::cross(sub(p[1], p[0]), sub(p[2], p[0])));
        let mean = [[0, 1], [1, 2], [2, 0]]
            .iter()
            .map(|[i, j]| offset[edges[&[f[*i].min(f[*j]), f[*i].max(f[*j])]]])
            .sum::<f64>()
            / 3.;
        for &v in f {
            weighted[v] += a * mean;
            area[v] += a;
        }
    }
    // Periodic images share one neighbourhood, split between the two sides
    // of the box: they pool their facets and move by one vector.
    let mut groups = BTreeMap::<[i64; 3], Vec<usize>>::new();
    for v in (0..mesh.points.len()).filter(|&v| area[v] > 0.) {
        groups.entry(g.rank(mesh.points[v])).or_default().push(v);
    }
    // An edge image with no incident wall facets has no balancing offset.
    let mut cap_only = FastMap::<[i64; 3], Vec<usize>>::default();
    if o.periodic.contains(&true) {
        for (v, &p) in mesh.points.iter().enumerate() {
            if area[v] == 0. && (0..3).any(|a| o.periodic[a] && on_plane(p, a)) {
                let key = g.rank(p);
                if hold_cap_images {
                    groups.remove(&key);
                } else if groups.contains_key(&key) {
                    cap_only.entry(key).or_default().push(v);
                }
            }
        }
    }
    let groups: Vec<Vec<usize>> = groups.into_values().collect();
    let at: Vec<Point> = groups.iter().map(|m| mesh.points[m[0]]).collect();
    let (values, gradients) = g.values_and_gradients(&at);
    // Only wall vertices move.
    let mut incident = vec![Vec::<u32>::new(); mesh.points.len()];
    for (t, tet) in mesh.tets.iter().enumerate() {
        for &v in tet {
            if area[v] > 0. {
                incident[v].push(t as u32);
            }
        }
    }
    let limit = 0.5 * o.geometry_tolerance;
    let floor = o.minimum_quality.max(0.2);
    let shape = |points: &[Point], t: usize| {
        let p = mesh.tets[t].map(|i| points[i]);
        let det = determinant(p);
        mmg_from_det(p, det)
    };
    let initial: Vec<f64> = (0..mesh.tets.len())
        .map(|t| shape(&mesh.points, t))
        .collect();
    // No move may leave an element worse than the worst the mesh had.
    let floor = floor.max(initial.iter().copied().fold(f64::INFINITY, f64::min));
    // Moves are recorded as the group they moved, by its place in `applied`.
    const UNMOVED: u32 = u32::MAX;
    let start = mesh.points.clone();
    let mut applied: Vec<usize> = Vec::new();
    let mut group_of = vec![UNMOVED; mesh.points.len()];
    let mut full_steps = (0..groups.len()).map(|i| (i, false));
    let mut deferred = VecDeque::new();
    for visit in 0.. {
        let Some((index, retry)) = full_steps.next().or_else(|| deferred.pop_front()) else {
            break;
        };
        let members = &groups[index];
        let value = values[index];
        let gradient = gradients[index];
        if visit % POLL == 0 {
            g.check()?;
        }
        // Outward normal, kept in every box plane an image lies in.
        let side = if g.band() { value.signum() } else { 1. };
        let mut normal: Point = std::array::from_fn(|a| {
            if members.iter().any(|&v| on_plane(mesh.points[v], a)) {
                0.
            } else {
                side * gradient[a]
            }
        });
        let length = norm(normal);
        if !(length > 0. && length.is_finite()) {
            continue;
        }
        normal = normal.map(|x| x / length);
        let step = (members.iter().map(|&v| weighted[v]).sum::<f64>()
            / members.iter().map(|&v| area[v]).sum::<f64>())
        .clamp(-limit, limit);
        if step == 0. {
            continue;
        }
        let quality = |points: &[Point], v: usize| {
            incident[v]
                .iter()
                .map(|&t| {
                    let p = mesh.tets[t as usize].map(|i| points[i]);
                    let det = determinant(p);
                    mmg_from_det(p, det)
                })
                .fold(f64::INFINITY, f64::min)
        };
        let before: Vec<f64> = members.iter().map(|&v| quality(&mesh.points, v)).collect();
        let mut try_step = |fraction: f64| {
            for &v in members {
                mesh.points[v] = std::array::from_fn(|a| start[v][a] + fraction * step * normal[a]);
            }
            members.iter().zip(&before).all(|(&v, &b)| {
                g.contains(mesh.points[v]) && quality(&mesh.points, v) >= b.min(floor)
            })
        };
        let mut kept = try_step(1.);
        let residual = side * (value - g.level(value, g.threshold()));
        if !kept && retry {
            // Defeaturing can leave a vertex off the wall. When balancing
            // points back toward its level but a tet limits the full offset,
            // recover the admissible part to 1/64 of the proposed step.
            let (mut lower, mut upper) = (0., 1.);
            for _ in 0..6 {
                let middle = 0.5 * (lower + upper);
                if try_step(middle) {
                    lower = middle;
                } else {
                    upper = middle;
                }
            }
            kept = lower > 0. && try_step(lower);
        } else if !kept && (residual + step * length).abs() < residual.abs() {
            // First let neighbouring groups take their full balancing offsets.
            // An early partial move can otherwise consume their quality margin.
            deferred.push_back((index, true));
        }
        if kept {
            for &v in members {
                group_of[v] = applied.len() as u32;
            }
            applied.push(index);
        } else {
            for &v in members {
                mesh.points[v] = start[v];
            }
        }
    }
    let moved_by = |v: &usize| (group_of[*v] != UNMOVED).then_some(group_of[*v] as usize);
    // A facet between facets of other sizes can end up farther from the wall
    // than it was: its vertices return, until no facet exceeds the working
    // tolerance because of a move.
    let mut reverted = vec![false; applied.len()];
    let mut measured = Measured::default();
    for _ in 0..4 {
        let mut undo: Vec<usize> = Vec::new();
        measured.facets.clear();
        measured.facets.resize(mesh.surface.len(), None);
        measure_facets_dedup(
            &mesh.points,
            &wall,
            g,
            o.adapt.is_some(),
            |fi, error, at| {
                let index = wall_index[fi];
                measured.facets[index] = Some((error, at));
                if error > WORKING_TOLERANCE * o.geometry_tolerance {
                    undo.extend(
                        wall[fi]
                            .iter()
                            .filter_map(moved_by)
                            .filter(|&i| !reverted[i]),
                    );
                }
            },
        )?;
        if undo.is_empty() {
            measured.points.clone_from(&mesh.points);
            break;
        }
        for index in undo {
            if !std::mem::replace(&mut reverted[index], true) {
                for &v in &groups[applied[index]] {
                    mesh.points[v] = start[v];
                }
            }
        }
    }
    // Each move was checked against the neighbours as they stood then. Moves
    // returned since can leave an element worse than either state allowed:
    // the moves around it return too, down to the initial mesh if need be.
    loop {
        let mut undo: Vec<usize> = Vec::new();
        for (t, tet) in mesh.tets.iter().enumerate() {
            if tet.iter().filter_map(moved_by).any(|i| !reverted[i])
                && shape(&mesh.points, t) < initial[t].min(floor)
            {
                undo.extend(tet.iter().filter_map(moved_by).filter(|&i| !reverted[i]));
            }
        }
        // A cap vertex can tip a wall face past the field normal while all
        // its tets stay positive. Recheck after each rollback: neighbouring
        // faces can now have a different combination of original and moved nodes.
        if o.minimum_quality > 0. {
            for facets in wall.chunks(1024) {
                let changed: Vec<_> = facets
                    .iter()
                    .filter(|f| f.iter().filter_map(moved_by).any(|i| !reverted[i]))
                    .collect();
                let triangles: Vec<_> = changed.iter().map(|f| f.map(|v| mesh.points[v])).collect();
                for (face, outward) in changed.into_iter().zip(g.outward_facets(&triangles)) {
                    if !outward {
                        undo.extend(face.iter().filter_map(moved_by).filter(|&i| !reverted[i]));
                    }
                }
                g.check()?;
            }
        }
        if undo.is_empty() {
            break;
        }
        for index in undo {
            if !std::mem::replace(&mut reverted[index], true) {
                for &v in &groups[applied[index]] {
                    mesh.points[v] = start[v];
                }
            }
        }
    }
    let retained = applied
        .iter()
        .zip(&reverted)
        .filter(|(_, undone)| !**undone)
        .map(|(&index, _)| &groups[index]);
    let moved = retained.clone().map(Vec::len).sum();
    if !cap_only.is_empty() {
        let mut junction = FastSet::<usize>::default();
        for members in retained {
            if let Some(partners) = cap_only.get(&g.rank(start[members[0]])) {
                junction.extend(members);
                junction.extend(partners);
            }
        }
        if !junction.is_empty() {
            let mut checked = mesh.points.clone();
            weld_periodic_images(&mut checked, o.bounds, o.periodic);
            if let Err(pair_error) = periodic_pairs(&checked, &mesh.surface, o.bounds, o.periodic) {
                // The ordinary move would separate periodic partners. Retry
                // with their whole group fixed, then check its incident tets.
                mesh.points = start;
                let repaired = balance_volume_trial(mesh, g, true)?;
                if o.adapt.is_some()
                    && o.minimum_quality > 0.
                    && mesh.tets.iter().any(|tet| {
                        tet.iter().any(|v| junction.contains(v))
                            && quality(tet.map(|v| mesh.points[v])).powf(1.5) < SHAPE_TARGET
                    })
                {
                    // A poorly shaped adaptive junction still needs the
                    // normal lattice fallback for the original cap failure.
                    return Err(pair_error);
                }
                return Ok(repaired);
            }
        }
    }
    Ok((moved, measured))
}

/// Reference lines per lattice cell and axis when sampling the wall of a
/// lattice mesh, and of an adapted one. Adaptation coarsens, so it is where
/// a feature gets lost and where the finer sampling pays for itself.
const COVERAGE_LINES: [usize; 2] = [2, 3];
/// Finest reference grid per axis, which bounds the cost on fine lattices.
const COVERAGE_GRID: usize = 192;

/// Closest point of triangle `t` to `p` (Ericson, Real-Time Collision Detection).
fn closest_on_triangle(p: Point, t: [Point; 3]) -> Point {
    let [a, b, c] = t;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let (d1, d2) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0. && d2 <= 0. {
        return a;
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0. && d4 <= d3 {
        return b;
    }
    let along = |from: Point, edge: Point, w: f64| -> Point {
        std::array::from_fn(|k| from[k] + w * edge[k])
    };
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0. && d1 >= 0. && d3 <= 0. {
        return along(a, ab, d1 / (d1 - d3));
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0. && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0. && d2 >= 0. && d6 <= 0. {
        return along(a, ac, d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0. && d4 - d3 >= 0. && d5 - d6 >= 0. {
        return along(b, sub(c, b), (d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }
    let denominator = va + vb + vc;
    if denominator == 0. {
        return a;
    }
    let (v, w) = (vb / denominator, vc / denominator);
    std::array::from_fn(|k| a[k] + v * ab[k] + w * ac[k])
}

/// Largest sampled distance from the wall of the solid to the meshed wall.
///
/// The facet samples of the geometry gate measure the mesh against the wall.
/// A feature the mesh lost, or a crease it cut across, has no facet there, so
/// only wall points can report it. They are taken where the lines of a grid
/// finer than the lattice cross the wall, located by bisection, which needs
/// nothing of the field but its sign. Distances beyond the reach of the
/// search are reported as that reach.
fn wall_coverage<F: ScalarField>(wall: &[[Point; 3]], g: &Context<F>) -> Result<f64, String> {
    if wall.is_empty() && !g.gaps_resolved {
        return Ok(0.);
    }
    let o = g.options;
    let [lo, hi] = o.bounds;
    let lines = COVERAGE_LINES[usize::from(o.adapt.is_some())];
    let n: [usize; 3] = o.cells.map(|c| (lines * c).min(COVERAGE_GRID));
    let step: Point = std::array::from_fn(|a| (hi[a] - lo[a]) / n[a] as f64);
    let h = (0..3)
        .map(|a| (hi[a] - lo[a]) / o.cells[a] as f64)
        .fold(0., f64::max);
    let reach = (4. * o.geometry_tolerance).min(2. * h);
    // Negative in the solid.
    let residual = |v: f64| {
        if g.band() { v.abs() - g.threshold() } else { v }
    };
    let node = |i: usize, j: usize, k: usize| -> Point {
        [
            lo[0] + (i as f64 + 0.5) * step[0],
            lo[1] + (j as f64 + 0.5) * step[1],
            lo[2] + (k as f64 + 0.5) * step[2],
        ]
    };
    let mut grid: Vec<f32> = Vec::with_capacity(n[0] * n[1] * n[2]);
    let mut batch = Vec::with_capacity(4096);
    for k in 0..n[2] {
        for j in 0..n[1] {
            for i in 0..n[0] {
                batch.push(node(i, j, k));
                if batch.len() == 4096 {
                    g.check()?;
                    grid.extend(g.values(&batch).into_iter().map(|v| residual(v) as f32));
                    batch.clear();
                }
            }
        }
    }
    grid.extend(g.values(&batch).into_iter().map(|v| residual(v) as f32));
    if wall.is_empty() {
        // Opposite signs on the coverage grid witness an implicit wall that the mesh lost.
        if grid.iter().any(|&v| v < 0.) && grid.iter().any(|&v| v > 0.) {
            return Err(
                "sampled solid and void but mesh has no implicit wall; increase resolution".into(),
            );
        }
        return Ok(0.);
    }
    let at = |i: usize, j: usize, k: usize| f64::from(grid[i + n[0] * (j + n[1] * k)]);
    // Segments across the wall, solid end first, with the residuals there.
    let mut ends: Vec<([Point; 2], [f64; 2])> = Vec::new();
    for k in 0..n[2] {
        for j in 0..n[1] {
            g.check()?;
            for i in 0..n[0] {
                for (a, next) in [(i + 1, j, k), (i, j + 1, k), (i, j, k + 1)]
                    .into_iter()
                    .enumerate()
                {
                    if [next.0, next.1, next.2][a] == n[a] {
                        continue;
                    }
                    let (here, there) = (at(i, j, k), at(next.0, next.1, next.2));
                    if (here < 0.) != (there < 0.) {
                        let (p, q) = (node(i, j, k), node(next.0, next.1, next.2));
                        ends.push(if here < 0. {
                            ([p, q], [here, there])
                        } else {
                            ([q, p], [there, here])
                        });
                    }
                }
            }
        }
    }
    // Two bisections, then the chord of the last bracket: the root is then
    // known to a small fraction of the reference step at three evaluations.
    for _ in 0..2 {
        g.check()?;
        let middle: Vec<Point> = ends
            .iter()
            .map(|([p, q], _)| std::array::from_fn(|a| 0.5 * (p[a] + q[a])))
            .collect();
        for (chunk, start) in middle.chunks(4096).zip((0..).step_by(4096)) {
            g.check()?;
            for (offset, v) in g.values(chunk).into_iter().enumerate() {
                let (r, e) = (residual(v), start + offset);
                let end = usize::from(r >= 0.);
                ends[e].0[end] = middle[e];
                ends[e].1[end] = r;
            }
        }
    }
    let roots: Vec<Point> = ends
        .into_iter()
        .map(|([p, q], [inner, outer])| {
            let w = if outer > inner {
                (-inner / (outer - inner)).clamp(0., 1.)
            } else {
                0.5
            };
            std::array::from_fn(|a| p[a] + w * (q[a] - p[a]))
        })
        .collect();
    // Facets by the cells their boxes overlap. A cell is at least a reach
    // wide, so every facet within reach of a point is listed in the cell of
    // that point or in one of the twenty-six around it.
    let cell = reach.max(h);
    let dims: [usize; 3] = std::array::from_fn(|a| (((hi[a] - lo[a]) / cell).floor() as usize) + 1);
    let bin_coord = |p: Point| -> [usize; 3] {
        std::array::from_fn(|a| {
            let v = ((p[a] - lo[a]) / cell).floor();
            if v <= 0. {
                0
            } else {
                (v as usize).min(dims[a] - 1)
            }
        })
    };
    let bin_index = |x: usize, y: usize, z: usize| x + dims[0] * (y + dims[1] * z);
    let mut bins = vec![Vec::<u32>::new(); dims[0] * dims[1] * dims[2]];
    for (f, t) in wall.iter().enumerate() {
        let low = bin_coord(std::array::from_fn(|a| {
            t.iter().map(|p| p[a]).fold(f64::INFINITY, f64::min)
        }));
        let high = bin_coord(std::array::from_fn(|a| {
            t.iter().map(|p| p[a]).fold(f64::NEG_INFINITY, f64::max)
        }));
        for z in low[2]..=high[2] {
            for y in low[1]..=high[1] {
                for x in low[0]..=high[0] {
                    bins[bin_index(x, y, z)].push(f as u32);
                }
            }
        }
    }
    let reach2 = reach * reach;
    let search_root = |root: Point, worst2: f64| -> f64 {
        let [cx, cy, cz] = bin_coord(root);
        let mut nearest2 = reach2;
        let xs = [cx, cx.wrapping_sub(1), cx + 1];
        let ys = [cy, cy.wrapping_sub(1), cy + 1];
        let zs = [cz, cz.wrapping_sub(1), cz + 1];
        for x in xs {
            if x >= dims[0] {
                continue;
            }
            for y in ys {
                if y >= dims[1] {
                    continue;
                }
                for z in zs {
                    if z >= dims[2] {
                        continue;
                    }
                    for &f in &bins[bin_index(x, y, z)] {
                        let on = closest_on_triangle(root, wall[f as usize]);
                        let d = sub(on, root);
                        let d2 = dot(d, d);
                        if d2 < nearest2 {
                            nearest2 = d2;
                            // One triangle this close proves this root cannot increase the maximum.
                            if nearest2 <= worst2 {
                                return worst2;
                            }
                        }
                    }
                }
            }
        }
        nearest2
    };
    let worst2 = if g.workers.limit > 1
        && roots.len() >= 512
        && let Ok(Some(pool)) = g.workers.pool()
    {
        g.check()?;
        // Non-negative finite IEEE-754 floats preserve numeric order in their bit pattern.
        let shared_worst2 = AtomicU64::new(0.0_f64.to_bits());
        let max2 = pool.install(|| {
            roots
                .par_chunks(256)
                .map(|chunk| {
                    let mut local_worst2 = f64::from_bits(shared_worst2.load(Ordering::Relaxed));
                    for &root in chunk {
                        let d2 = search_root(root, local_worst2);
                        if d2 > local_worst2 {
                            local_worst2 = d2;
                            shared_worst2.fetch_max(d2.to_bits(), Ordering::Relaxed);
                        } else {
                            let global = f64::from_bits(shared_worst2.load(Ordering::Relaxed));
                            if global > local_worst2 {
                                local_worst2 = global;
                            }
                        }
                    }
                    local_worst2
                })
                .reduce(|| 0., f64::max)
        });
        g.check()?;
        max2
    } else {
        let mut worst2: f64 = 0.;
        for (index, root) in roots.into_iter().enumerate() {
            if index % POLL == 0 {
                g.check()?;
            }
            let d2 = search_root(root, worst2);
            if d2 > worst2 {
                worst2 = d2;
            }
        }
        worst2
    };
    Ok(worst2.sqrt())
}

/// Elements with the centroid or an edge midpoint outside the solid by more
/// than the geometry tolerance, each with that distance and the sample.
///
/// Lattice nodes on either side of a gap narrower than a cell are both inside,
/// so the elements between them are kept and bridge the gap. A sample of an
/// element is never farther from the solid than its nearest vertex, which
/// bounds the first-order estimate where the gradients of the two walls cancel.
fn elements_outside<F: ScalarField>(
    mesh: &Mesh,
    g: &Context<F>,
) -> Result<Vec<(usize, f64, Point)>, String> {
    g.check()?;
    const PAIRS: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
    // Centroids first, then each edge once.
    let mut samples: Vec<(Point, f64)> = mesh
        .tets
        .iter()
        .map(|t| {
            let c: Point =
                std::array::from_fn(|a| t.iter().map(|&i| mesh.points[i][a]).sum::<f64>() / 4.);
            let nearest = t
                .iter()
                .map(|&i| norm(sub(mesh.points[i], c)))
                .fold(f64::INFINITY, f64::min);
            (c, nearest)
        })
        .collect();
    let mut edges = FastMap::<[usize; 2], usize>::default();
    edges.reserve(mesh.tets.len() * 2);
    for t in &mesh.tets {
        for [i, j] in PAIRS {
            let key = [t[i].min(t[j]), t[i].max(t[j])];
            edges.entry(key).or_insert_with(|| {
                let (p, q) = (mesh.points[key[0]], mesh.points[key[1]]);
                samples.push((
                    std::array::from_fn(|a| (p[a] + q[a]) / 2.),
                    norm(sub(p, q)) / 2.,
                ));
                samples.len() - 1
            });
        }
    }
    let residual = |v: f64| if g.band() { v.abs() - g.threshold() } else { v };
    let mut distance = vec![0.; samples.len()];
    for (chunk, start) in samples.chunks(4096).zip((0..).step_by(4096)) {
        g.check()?;
        let points: Vec<Point> = chunk.iter().map(|s| s.0).collect();
        let outside: Vec<(usize, f64)> = g
            .values(&points)
            .into_iter()
            .enumerate()
            .filter_map(|(i, v)| (residual(v) > 0.).then_some((i, v)))
            .collect();
        if outside.is_empty() {
            continue;
        }
        let outside_points: Vec<Point> = outside.iter().map(|&(i, _)| points[i]).collect();
        let gradients = g.gradients(&outside_points);
        for (&(i, v), gradient) in outside.iter().zip(gradients) {
            distance[start + i] = wall_distance(residual(v), gradient, [false; 3]).min(chunk[i].1);
        }
    }
    let mut found = Vec::new();
    for (t, tet) in mesh.tets.iter().enumerate() {
        let mut worst = (distance[t], samples[t].0);
        for [i, j] in PAIRS {
            let e = edges[&[tet[i].min(tet[j]), tet[i].max(tet[j])]];
            if distance[e] > worst.0 {
                worst = (distance[e], samples[e].0);
            }
        }
        if worst.0 > g.options.geometry_tolerance {
            found.push((t, worst.0, worst.1));
        }
    }
    Ok(found)
}

/// Remove the elements that bridge a gap narrower than a cell and return
/// their number. The mesh is left untouched when the removal would pinch
/// the boundary.
fn remove_bridging_elements<F: ScalarField>(
    mesh: &mut Mesh,
    g: &Context<F>,
    h: f64,
) -> Result<usize, String> {
    let outside = elements_outside(mesh, g)?;
    if outside.is_empty() {
        return Ok(0);
    }
    let mut keep = vec![true; mesh.tets.len()];
    for &(t, _, _) in &outside {
        keep[t] = false;
    }
    let tets: Vec<_> = mesh
        .tets
        .iter()
        .zip(&keep)
        .filter_map(|(t, &kept)| kept.then_some(*t))
        .collect();
    let Ok(surface) = crate::boundary(&tets) else {
        return Ok(0);
    };
    if !nonmanifold_vertices(&surface, mesh.points.len()).is_empty()
        || !unmatched_cap_vertices(&mesh.points, &surface, g.options.bounds, g.options.periodic)
            .is_empty()
    {
        return Ok(0);
    }
    // Vertices the removal exposed were interior: bring them onto the wall
    // where that keeps their elements valid. The optimizer that follows
    // recovers the shape this costs.
    let mut exposed = vec![false; mesh.points.len()];
    for f in &surface {
        for &v in f {
            exposed[v] = true;
        }
    }
    for f in &mesh.surface {
        for &v in f {
            exposed[v] = false;
        }
    }
    let mut incident = vec![Vec::new(); mesh.points.len()];
    for (t, tet) in tets.iter().enumerate() {
        for &v in tet {
            incident[v].push(t);
        }
    }
    for v in (0..mesh.points.len()).filter(|&v| exposed[v]) {
        let original = mesh.points[v];
        let level = g.level(g.value(original), g.threshold());
        let locked = g.locked(original);
        let mut p = original;
        for _ in 0..8 {
            let f = g.value(p) - level;
            if f.abs() < 1e-13 {
                break;
            }
            let mut gradient = g.gradient(p);
            for a in 0..3 {
                if locked[a] {
                    gradient[a] = 0.;
                }
            }
            let g2 = dot(gradient, gradient);
            if g2 < 1e-20 {
                break;
            }
            p = std::array::from_fn(|a| p[a] - f * gradient[a] / g2);
        }
        let worst = |points: &[Point]| {
            incident[v]
                .iter()
                .map(|&t| {
                    // The shape measure ignores orientation: an inverted
                    // element must not pass for a well-shaped one.
                    let p = tets[t].map(|i| points[i]);
                    if determinant(p) > 0. { quality(p) } else { 0. }
                })
                .fold(f64::INFINITY, f64::min)
        };
        let before = worst(&mesh.points);
        mesh.points[v] = p;
        if !(g.contains(p)
            && norm(sub(p, original)) <= h
            && (g.value(p) - level).abs() < 1e-11
            && worst(&mesh.points) >= before.min(0.05)
            && worst(&mesh.points) > 0.)
        {
            mesh.points[v] = original;
        }
    }
    mesh.tets = tets;
    mesh.surface = surface;
    Ok(outside.len())
}

/// Samples per boundary facet: three vertices, the centroid and three edge midpoints.
const FACET_SAMPLES: usize = 7;

/// The samples of one facet, vertices first, each with the box axes its
/// distance is measured without. `in_plane` holds a sample lying in a box
/// plane to that plane.
fn facet_samples(
    p: [Point; 3],
    bounds: [Point; 2],
    in_plane: bool,
) -> [(Point, [bool; 3]); FACET_SAMPLES] {
    let [lo, hi] = bounds;
    let lock = |q: &[Point]| -> [bool; 3] {
        std::array::from_fn(|a| {
            in_plane && (q.iter().all(|v| v[a] == lo[a]) || q.iter().all(|v| v[a] == hi[a]))
        })
    };
    let middle =
        |i: usize, j: usize| -> Point { std::array::from_fn(|a| (p[i][a] + p[j][a]) / 2.) };
    [
        (p[0], lock(&p[..1])),
        (p[1], lock(&p[1..2])),
        (p[2], lock(&p[2..])),
        (
            std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.),
            [false; 3],
        ),
        (middle(0, 1), lock(&[p[0], p[1]])),
        (middle(1, 2), lock(&[p[1], p[2]])),
        (middle(2, 0), lock(&[p[2], p[0]])),
    ]
}

/// Largest wall distance over one facet's samples, vertices first, and the
/// sample that reaches it.
///
/// `|f| / |grad f|` overestimates without bound near a critical point of the
/// field. A sample of the facet is never farther from the wall than a vertex
/// of that facet plus that vertex's own distance, which bounds the estimate.
fn facet_distance(vertices: [Point; 3], estimates: &[f64]) -> (f64, Point) {
    let centroid: Point =
        std::array::from_fn(|a| (vertices[0][a] + vertices[1][a] + vertices[2][a]) / 3.);
    let midpoint = |i: usize, j: usize| -> Point {
        std::array::from_fn(|a| (vertices[i][a] + vertices[j][a]) / 2.)
    };
    let interior = [centroid, midpoint(0, 1), midpoint(1, 2), midpoint(2, 0)];
    let mut worst = (0_f64, vertices[0]);
    for (&estimate, vertex) in estimates[..3].iter().zip(vertices) {
        if estimate > worst.0 {
            worst = (estimate, vertex);
        }
    }
    for (&estimate, sample) in estimates[3..].iter().zip(interior) {
        let bound = (0..3)
            .map(|i| norm(sub(vertices[i], sample)) + estimates[i])
            .fold(f64::INFINITY, f64::min);
        if estimate.min(bound) > worst.0 {
            worst = (estimate.min(bound), sample);
        }
    }
    worst
}

#[cfg(test)]
mod topology_tests {
    use super::nonmanifold_vertices;

    #[test]
    fn optional_trial_preserves_callback_errors_and_nonfinite_samples() {
        use super::*;
        struct Field(AtomicBool);
        impl ScalarField for Field {
            fn value(&self, _: Point) -> f64 {
                f64::NAN
            }
            fn check(&self) -> Result<(), String> {
                if self.0.swap(false, Ordering::Relaxed) {
                    return Err("callback stopped".into());
                }
                Ok(())
            }
        }
        let g = Context {
            workers: &crate::workers::Workers::new(1),
            field: &Field(AtomicBool::new(true)),
            constraints: None,
            halfspaces: None,
            halfspace_regions: None,
            size_field: None,
            background: None,
            #[cfg(feature = "experimental-quads")]
            linear_observer: None,
            options: Options::default(),
            center: 0.,
            scale: 1.,
            optimizer_length: 1.,
            invalid: AtomicBool::new(false),
            gaps_resolved: false,
        };
        let trial = |tet: crate::Tet| {
            let mesh = Mesh {
                points: vec![[0.2; 3], [0.3, 0.2, 0.2], [0.2, 0.3, 0.2], [0.2, 0.2, 0.3]],
                tets: vec![tet],
                surface: crate::boundary(&[tet]).unwrap(),
            };
            g.optional_trial(check(mesh, &g, None, false, &Measured::default()).map(|_| ()))
        };
        assert_eq!(trial([1, 0, 2, 3]), Ok(None));
        assert_eq!(trial([0, 1, 2, 3]), Err("callback stopped".into()));
        assert_eq!(
            trial([0, 1, 2, 3]),
            Err("field or gradient returned nonfinite values".into())
        );
    }

    #[test]
    fn sharing_snaps_only_copies_true_periodic_images() {
        let context = super::Context {
            workers: &crate::workers::Workers::new(1),
            field: &|p: crate::Point| p[2] - 0.5,
            constraints: None,
            halfspaces: None,
            halfspace_regions: None,
            size_field: None,
            background: None,
            #[cfg(feature = "experimental-quads")]
            linear_observer: None,
            options: super::Options {
                periodic: [true, false, false],
                ..Default::default()
            },
            center: 0.,
            scale: 1.,
            optimizer_length: 1.,
            invalid: std::sync::atomic::AtomicBool::new(false),
            gaps_resolved: false,
        };
        // These two distinct z coordinates round to the same triangulation rank.
        let (a, b) = (0.5 - 2e-12, 0.5 + 2e-12);
        let lattice = [
            [0., 0., a],
            [0., 0., b],
            [1., -0., a],
            [1., -0., b],
            [0.5, 0.5, a],
            [0.5, 0.5, b],
        ];
        let mut points = lattice;
        let mut values = lattice.map(|p| p[2] - 0.5);
        // Model one image snapping to the wall. Its neighbour still lies outside.
        points[0][2] = 0.5;
        values[0] = 0.;
        super::share_snapped_images(&mut points, &mut values, &lattice, &context);
        assert_eq!(points[2], [1., 0., 0.5]);
        assert_eq!(values[2], 0.);
        for i in [1, 3, 4, 5] {
            assert_eq!(points[i], lattice[i]);
            assert_eq!(values[i], lattice[i][2] - 0.5);
        }
    }

    #[test]
    fn welding_reunites_images_that_straddle_a_rounding_boundary() {
        // Observed on a spinodoid: the images differ by 1.5e-14 and round to
        // different coordinate keys, which read as an unmatched cap node.
        let key = |z: f64| ((z + 0.5) * 1e11).round() as i64;
        let bounds = [[-0.5; 3], [0.5; 3]];
        let mut points = vec![
            [-0.066_985_937_411_702_25, -0.5, 0.297_619_743_944_991_8],
            [-0.066_985_937_411_702_4, 0.5, 0.297_619_743_945_007_1],
            [0.2, 0.5, 0.1],
            [0.5, 0.5, 0.297_619_743_945_007_1],
        ];
        assert_ne!(key(points[0][2]), key(points[1][2]));
        let far = points[2];
        super::weld_periodic_images(&mut points, bounds, [true; 3]);
        assert_eq!(points[1], [points[0][0], 0.5, points[0][2]]);
        assert_eq!(points[2], far);
        // No image on the low face within reach: left alone.
        assert_eq!(
            points[3][2].to_bits(),
            0.297_619_743_945_007_1_f64.to_bits()
        );
        let mut fixed = points.clone();
        super::weld_periodic_images(&mut fixed, bounds, [true, false, true]);
        assert_eq!(fixed, points);
    }

    #[test]
    fn welding_preserves_distinct_adjacent_cap_nodes() {
        let bounds = [[0.; 3], [1.; 3]];
        let periodic = [true, false, false];
        let mut points = [
            [0., 0.25, 0.5],
            [0., 0.25 + 4e-10, 0.5],
            [0., 0.25, 0.6],
            [1., 0.25, 0.5],
            [1., 0.25 + 4e-10, 0.5],
            [1., 0.25, 0.6],
        ];
        let caps = [[0, 1, 2], [3, 5, 4]];
        let pairs = super::periodic_pairs(&points, &caps, bounds, periodic).unwrap();
        assert_eq!(pairs[0].len(), 3);
        super::weld_periodic_images(&mut points, bounds, periodic);
        assert_eq!(
            super::periodic_pairs(&points, &caps, bounds, periodic).unwrap(),
            pairs
        );
    }

    #[test]
    fn wall_distance_retains_real_misses_and_zero_gradients() {
        use super::wall_distance;

        let eps = f64::EPSILON;
        assert_eq!(wall_distance(0., [0.; 3], [true; 3]), 0.);
        assert_eq!(wall_distance(-eps, [1., 0., 0.], [true; 3]), eps);
        assert!(wall_distance(1e-12, [1.; 3], [true; 3]).is_infinite());
        assert!(wall_distance(eps, [0.; 3], [true; 3]).is_infinite());
        assert!(wall_distance(eps, [1., 0., 0.], [true, false, false]).is_infinite());
        assert!(wall_distance(eps, [1e-20, 0., 0.], [true; 3]) > 0.002);
        assert!(wall_distance(eps, [f64::MAX; 3], [true; 3]).is_infinite());
        assert!(wall_distance(0.02, [f64::MAX; 3], [false; 3]).is_infinite());
        assert_eq!(wall_distance(0.02, [1., 2., 3.], [true, false, true]), 0.01);
    }

    #[cfg(feature = "experimental-quads")]
    struct RollbackTest {
        points: Vec<crate::Point>,
        values: Vec<f64>,
        reverted: usize,
        bad_counts: Vec<usize>,
    }

    #[cfg(feature = "experimental-quads")]
    fn rollback_fixture(
        points: &[crate::Point],
        tetrahedra: &[crate::Tet],
        moved: Vec<crate::Point>,
        original_values: &[f64],
        values: Vec<f64>,
        periodic: bool,
    ) -> RollbackTest {
        let field = |_: crate::Point| 0.5;
        let observed = std::sync::Mutex::new(Vec::new());
        let observer = |event: super::BackgroundObservation<'_>| {
            if let super::BackgroundObservation::Snap(state) = event {
                assert_eq!(state.topology_attempt, 3);
                observed.lock().unwrap().push(state.bad_tetrahedra.len());
            }
        };
        let background = super::Background {
            points,
            tetrahedra,
            observer: Some(&observer),
        };
        let context = super::Context {
            workers: &crate::workers::Workers::new(1),
            field: &field,
            constraints: None,
            halfspaces: None,
            halfspace_regions: None,
            size_field: None,
            background: Some(background),
            linear_observer: None,
            options: super::Options {
                bounds: [[-0.5; 3], [0.5; 3]],
                region: super::Region::Band {
                    lower: -1.,
                    upper: 1.,
                },
                periodic: [periodic, false, false],
                ..Default::default()
            },
            center: 0.,
            scale: 1.,
            optimizer_length: 1.,
            invalid: std::sync::atomic::AtomicBool::new(false),
            gaps_resolved: false,
        };
        let mut builder = crate::Builder {
            geometry: &context,
            points: moved,
            values,
            edges: super::FastMap::default(),
            threshold: 1.,
            presolved_edges: super::FastMap::default(),
        };
        let reverted =
            super::restore_background_snaps(&mut builder, &context, background, original_values, 3)
                .unwrap();
        // Exercise the real clipping guards as well as the restoration helper.
        assert!(super::clip_background(&mut builder, &context, background).is_ok());
        RollbackTest {
            points: builder.points[..points.len()].to_vec(),
            values: builder.values[..points.len()].to_vec(),
            reverted,
            bad_counts: observed.into_inner().unwrap(),
        }
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn supplied_background_snap_rollback_preserves_guard_semantics() {
        let points = [[0.; 3], [0.1, 0., 0.], [0., 0.1, 0.], [0., 0., 0.1]];
        let tetrahedra = [[0, 1, 2, 3]];
        for (height, value, expected) in [(0.001, 0.5, 1), (0.001, 2., 0), (-0.1, 2., 1)] {
            let mut moved = points.to_vec();
            moved[3][2] = height;
            let result = rollback_fixture(
                &points,
                &tetrahedra,
                moved.clone(),
                &[value; 4],
                vec![value; 4],
                false,
            );
            assert_eq!(result.reverted, expected);
            assert_eq!(
                result.points,
                if expected == 0 {
                    moved
                } else {
                    points.to_vec()
                }
            );
            assert_eq!(result.values, vec![value; 4]);
            assert_eq!(*result.bad_counts.last().unwrap(), 0);
        }
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn supplied_background_snap_rollback_restores_periodic_value_only_changes() {
        let points = [
            [-0.5, 0., 0.],
            [-0.4, 0., 0.],
            [-0.5, 0.1, 0.],
            [-0.5, 0., 0.1],
            [0.5, 0., 0.],
            [0.4, 0., 0.],
            [0.5, 0.1, 0.],
            [0.5, 0., 0.1],
        ];
        let tetrahedra = [[0, 1, 2, 3], [4, 6, 5, 7]];
        let mut moved = points.to_vec();
        moved[3][2] = -0.01;
        let mut values = vec![0.5; 8];
        values[3] = 1.;
        values[7] = 1.; // Opposite point did not move, but its sampled value changed.
        let result = rollback_fixture(&points, &tetrahedra, moved, &[0.5; 8], values, true);
        assert_eq!(result.reverted, 2);
        assert_eq!(result.points, points);
        assert_eq!(result.values, vec![0.5; 8]);
        assert_eq!(result.bad_counts, [1, 0]);
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn supplied_background_snap_rollback_rescans_new_neighbor_failure() {
        // Tet A's determinant follows P.x; B follows Q.x-P.x. Restoring P
        // fixes A but inverts B, which requires another scan and Q restoration.
        let points = [
            [0.; 3],
            [0., 0.01, 0.],
            [0., 0., 0.01],
            [0.01, 0., 0.],
            [0.02, 0., 0.],
        ];
        let tetrahedra = [[0, 1, 2, 3], [3, 4, 1, 2]];
        let mut moved = points.to_vec();
        moved[3][0] = -0.01;
        moved[4][0] = -0.005;
        let result = rollback_fixture(&points, &tetrahedra, moved, &[0.5; 5], vec![0.5; 5], false);
        assert_eq!(result.reverted, 2);
        assert_eq!(result.points, points);
        assert_eq!(result.bad_counts, [1, 1, 0]);
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn scalar_observer_preserves_periodic_output() {
        for adaptive in [false, true] {
            let options = super::Options {
                cells: [4; 3],
                periodic: [true; 3],
                optimize_passes: 1,
                max_tetrahedra: 10_000,
                order: 2,
                adapt: adaptive.then_some(crate::tet_adapt::Options {
                    iterations: 0,
                    ..Default::default()
                }),
                ..Default::default()
            };
            let field = |_: crate::Point| -1.;
            let ordinary = super::generate(&field, options).unwrap();
            let stages = std::sync::Mutex::new(Vec::new());
            let observer = |stage, mesh: &crate::Mesh| {
                stages.lock().unwrap().push(stage);
                if stage == "final-linear" {
                    assert_eq!(mesh.points, ordinary.mesh.points);
                    assert_eq!(mesh.tets, ordinary.mesh.tets);
                    assert_eq!(mesh.surface, ordinary.mesh.surface);
                }
            };
            let traced = super::generate_with_observer(&field, None, options, &observer).unwrap();
            assert_eq!(ordinary.mesh.points, traced.mesh.points);
            assert_eq!(ordinary.mesh.tets, traced.mesh.tets);
            assert_eq!(ordinary.mesh.surface, traced.mesh.surface);
            assert_eq!(ordinary.boundary_tags, traced.boundary_tags);
            assert_eq!(ordinary.periodic_pairs, traced.periodic_pairs);
            assert_eq!(ordinary.diagnostics.volume, traced.diagnostics.volume);
            assert_eq!(
                ordinary.diagnostics.minimum_mmg_quality,
                traced.diagnostics.minimum_mmg_quality
            );
            let a = ordinary.quadratic.unwrap();
            let b = traced.quadratic.unwrap();
            assert_eq!(a.elements.points, b.elements.points);
            assert_eq!(a.elements.tets, b.elements.tets);
            assert_eq!(a.elements.surface, b.elements.surface);
            assert_eq!(a.periodic_pairs, b.periodic_pairs);
            let expected = if adaptive {
                vec![
                    "clipped",
                    "adapted",
                    "optimized",
                    "geometry-closed",
                    "final-linear",
                ]
            } else {
                vec!["clipped", "optimized", "geometry-refined", "final-linear"]
            };
            assert_eq!(*stages.lock().unwrap(), expected);
        }
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn scalar_observer_preserves_exact_rejection() {
        let field = |_: crate::Point| -1.;
        let options = super::Options {
            bounds: [[0.; 3], [1., 1., 0.001]],
            cells: [4; 3],
            optimize_passes: 0,
            minimum_quality: 0.05,
            max_tetrahedra: 10_000,
            ..Default::default()
        };
        let ordinary = super::generate(&field, options).err().unwrap().to_string();
        assert!(ordinary.contains("minimum MMG quality"));
        let final_quality = std::sync::Mutex::new(None);
        let observer = |stage, mesh: &crate::Mesh| {
            if stage == "final-linear" {
                *final_quality.lock().unwrap() = Some(
                    mesh.tets
                        .iter()
                        .map(|tet| crate::quality(tet.map(|i| mesh.points[i])).powf(1.5))
                        .fold(1., f64::min),
                );
            }
        };
        let traced = super::generate_with_observer(&field, None, options, &observer)
            .err()
            .unwrap()
            .to_string();
        assert_eq!(ordinary, traced);
        assert!(traced.contains(&format!(
            "minimum MMG quality {:e}",
            final_quality.into_inner().unwrap().unwrap()
        )));
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn supplied_background_snap_observer_preserves_native_output() {
        let options = super::Options {
            bounds: [[-0.5; 3], [0.5; 3]],
            cells: [4; 3],
            optimize_passes: 0,
            geometry_tolerance: 1.,
            order: 2,
            max_tetrahedra: 10_000,
            ..Default::default()
        };
        let background = super::generate(&|_: crate::Point| -1., options)
            .unwrap()
            .mesh;
        let field = |p: crate::Point| p[0] + 0.12;
        let ordinary =
            super::generate_with_background(&field, options, &background.points, &background.tets)
                .unwrap();
        let calls = std::sync::Mutex::new(0);
        let stages = std::sync::Mutex::new(Vec::new());
        let observer = |event: super::BackgroundObservation<'_>| match event {
            super::BackgroundObservation::Snap(state) => {
                assert_eq!(state.points.len(), background.points.len());
                assert_eq!(state.values.len(), background.points.len());
                *calls.lock().unwrap() += 1;
            }
            super::BackgroundObservation::Linear { stage, mesh } => {
                assert!(!mesh.tets.is_empty());
                stages.lock().unwrap().push(stage);
            }
        };
        let traced = super::generate_with_background_observer(
            &field,
            options,
            &background.points,
            &background.tets,
            &observer,
        )
        .unwrap();
        assert!(*calls.lock().unwrap() > 0);
        assert_eq!(
            *stages.lock().unwrap(),
            ["clipped", "optimized", "geometry-refined", "final-linear"]
        );
        assert_eq!(ordinary.mesh.points, traced.mesh.points);
        assert_eq!(ordinary.mesh.tets, traced.mesh.tets);
        assert_eq!(ordinary.mesh.surface, traced.mesh.surface);
        assert_eq!(
            ordinary.diagnostics.reverted_snap_vertices,
            traced.diagnostics.reverted_snap_vertices
        );
        let a = ordinary.quadratic.unwrap();
        let b = traced.quadratic.unwrap();
        assert_eq!(a.elements.points, b.elements.points);
        assert_eq!(a.elements.tets, b.elements.tets);
        assert_eq!(a.elements.surface, b.elements.surface);
        assert_eq!(a.periodic_pairs, b.periodic_pairs);
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn supplied_background_linear_observer_preserves_quality_rejection() {
        let field = |_: crate::Point| -1.;
        let options = super::Options {
            bounds: [[-0.5; 3], [0.5; 3]],
            cells: [4; 3],
            snap: 0.,
            optimize_passes: 0,
            geometry_tolerance: 1.,
            max_tetrahedra: 10_000,
            ..Default::default()
        };
        let background = super::generate(&field, options).unwrap().mesh;
        let first = background.tets[0];
        let center: crate::Point = std::array::from_fn(|axis| {
            0.995 * background.points[first[0]][axis]
                + 0.005 / 3.
                    * first[1..]
                        .iter()
                        .map(|&i| background.points[i][axis])
                        .sum::<f64>()
        });
        let mut points = background.points;
        let inserted = points.len();
        points.push(center);
        let mut tets = background.tets[1..].to_vec();
        for vertex in first {
            tets.push(first.map(|i| if i == vertex { inserted } else { i }));
        }
        let options = super::Options {
            minimum_quality: 0.1,
            ..options
        };
        let ordinary = super::generate_with_background(&field, options, &points, &tets)
            .err()
            .unwrap()
            .to_string();
        assert!(ordinary.contains("minimum MMG quality") && ordinary.contains("mesh rejected"));
        let observed = std::sync::Mutex::new(Vec::new());
        let observer = |event: super::BackgroundObservation<'_>| {
            if let super::BackgroundObservation::Linear { stage, mesh } = event {
                let q: Vec<_> = mesh
                    .tets
                    .iter()
                    .map(|tet| crate::quality(tet.map(|i| mesh.points[i])).powf(1.5))
                    .collect();
                observed.lock().unwrap().push((
                    stage,
                    mesh.tets.len(),
                    q.iter().copied().fold(1., f64::min),
                    q.iter().filter(|&&v| v < 0.1).count(),
                ));
            }
        };
        let traced =
            super::generate_with_background_observer(&field, options, &points, &tets, &observer)
                .err()
                .unwrap()
                .to_string();
        assert_eq!(ordinary, traced);
        let observed = observed.into_inner().unwrap();
        assert_eq!(
            observed.iter().map(|row| row.0).collect::<Vec<_>>(),
            ["clipped", "optimized", "geometry-refined", "final-linear"]
        );
        let last = observed.last().unwrap();
        assert_eq!(last.1, tets.len());
        assert!(last.2 < 0.1 && last.3 > 0);
        assert!(traced.contains(&format!("minimum MMG quality {:e}", last.2)));
        assert!(traced.contains(&format!("{} elements below 0.1", last.3)));
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn supplied_background_guard_uses_original_local_volume() {
        let field = |_: crate::Point| -1.;
        let points = [
            [0.4, 0.4, 0.4],
            [0.41, 0.4, 0.4],
            [0.4, 0.41, 0.4],
            [0.4, 0.4, 0.41],
        ];
        let tetrahedra = [[0, 1, 2, 3]];
        let background = super::Background {
            points: &points,
            tetrahedra: &tetrahedra,
            observer: None,
        };
        let context = super::Context {
            workers: &crate::workers::Workers::new(1),
            field: &field,
            constraints: None,
            halfspaces: None,
            halfspace_regions: None,
            size_field: None,
            background: Some(background),
            linear_observer: None,
            options: super::Options {
                cells: [4; 3],
                minimum_quality: 0.1,
                ..Default::default()
            },
            center: 0.,
            scale: 1.,
            optimizer_length: 1.,
            invalid: std::sync::atomic::AtomicBool::new(false),
            gaps_resolved: false,
        };
        let mut builder = crate::Builder {
            geometry: &context,
            points: points.to_vec(),
            values: vec![-1.; 4],
            edges: super::FastMap::default(),
            presolved_edges: super::FastMap::default(),
            threshold: 0.,
        };
        // The old absolute cell-scale check rejects even this untouched,
        // positive, good-quality tet. The real shared clipping path sees it.
        assert!(crate::quality(points).powf(1.5) > 0.1);
        assert!(
            super::clip_background_tet(
                &mut builder,
                &context,
                tetrahedra[0],
                0.25,
                0.,
                &mut Vec::new()
            )
            .unwrap_err()
            .contains("snapping degenerated")
        );
        let (mesh, _) = super::clip_background(&mut builder, &context, background).unwrap();
        assert_eq!(mesh.tets.len(), 1);
        assert!(crate::quality(mesh.tets[0].map(|i| mesh.points[i])).powf(1.5) > 0.1);
        // A true near-collapse and an inversion still fail. This is a scale
        // correction, not a relaxation of the dimensionless volume safeguard.
        builder.points[3][2] = 0.4001;
        assert!(
            super::clip_background(&mut builder, &context, background)
                .err()
                .unwrap()
                .contains("snapping degenerated")
        );
        builder.points[3][2] = 0.39;
        assert!(
            super::clip_background(&mut builder, &context, background)
                .err()
                .unwrap()
                .contains("snapping inverted")
        );
    }

    #[cfg(feature = "experimental-quads")]
    #[test]
    fn preflighted_background_recovers_a_sampled_void_and_rejects_invalid_input() {
        let options = super::Options {
            bounds: [[-0.5; 3], [0.5; 3]],
            cells: [4; 3],
            snap: 0.,
            optimize_passes: 0,
            geometry_tolerance: 1.,
            max_tetrahedra: 10_000,
            ..Default::default()
        };
        let background = super::generate(&|_: crate::Point| -1., options)
            .unwrap()
            .mesh;
        let first = background.tets[0];
        let center: crate::Point = std::array::from_fn(|a| {
            first.iter().map(|&i| background.points[i][a]).sum::<f64>() / 4.
        });
        let field = |p: crate::Point| {
            0.01_f64.powi(2)
                - p.into_iter()
                    .zip(center)
                    .map(|(x, c)| (x - c).powi(2))
                    .sum::<f64>()
        };
        let coarse =
            super::generate_with_background(&field, options, &background.points, &background.tets)
                .unwrap();
        assert!((coarse.diagnostics.volume - 1.).abs() < 1e-12);
        let mut points = background.points.clone();
        points.push(center);
        let new_node = points.len() - 1;
        let mut tets = background.tets[1..].to_vec();
        for vertex in first {
            tets.push(first.map(|i| if i == vertex { new_node } else { i }));
        }
        let refined = super::generate_with_background(&field, options, &points, &tets).unwrap();
        assert!(refined.diagnostics.volume < 1. - 1e-8);
        assert!(refined.boundary_tags.contains(&0));
        tets[0][0] = points.len();
        assert!(
            matches!(super::generate_with_background(&field, options, &points, &tets),
            Err(crate::MeshingError::InvalidOptions(message)) if message.contains("invalid node index"))
        );
    }

    #[test]
    fn schwarz_d_zero_level_periodic_regression() {
        let field = |p: crate::Point| {
            let [x, y, z] = p.map(|a| std::f64::consts::TAU * a);
            x.sin() * y.sin() * z.sin()
                + x.sin() * y.cos() * z.cos()
                + x.cos() * y.sin() * z.cos()
                + x.cos() * y.cos() * z.sin()
        };
        let output = super::generate(
            &field,
            super::Options {
                bounds: [[-0.5; 3], [0.5; 3]],
                cells: [4; 3],
                periodic: [true; 3],
                snap: 0.,
                optimize_passes: 0,
                geometry_tolerance: 1.,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(output.periodic_pairs.iter().all(|pairs| !pairs.is_empty()));
        assert!(output.mesh.points.contains(&[-0.5, 0.5, 0.5]));
        assert!(!output.mesh.points.contains(&[0.5, 0.5, 0.5]));
    }

    #[test]
    fn periodic_contact_nodes_still_require_complete_existing_image_classes() {
        let surface: Vec<[usize; 3]> = Vec::new();
        let mut points = vec![[-0.5, -0.5, 0.1], [0.5, 0.5, 0.1]];
        let check = |points: &[crate::Point]| {
            super::periodic_pairs(points, &surface, [[-0.5; 3], [0.5; 3]], [true, true, false])
        };
        assert!(
            check(&points)
                .unwrap_err()
                .contains("disconnected periodic")
        );
        points.push([0.5, -0.5, 0.1]);
        let pairs = check(&points).unwrap();
        assert_eq!(pairs[0], vec![[0, 2]]);
        assert_eq!(pairs[1], vec![[2, 1]]);
    }

    #[test]
    fn periodic_quadratic_caps_require_every_midpoint_on_the_matching_trace() {
        let lower = [
            [-0.5, -0.2, -0.2],
            [-0.5, 0.2, -0.2],
            [-0.5, 0., 0.2],
            [-0.5, 0., -0.2],
            [-0.5, 0.1, 0.],
            [-0.5, -0.1, 0.],
        ];
        let mut points = lower.to_vec();
        points.extend(lower.map(|p| [0.5, p[1], p[2]]));
        let surface = [[0, 1, 2, 3, 4, 5], [6, 7, 8, 9, 10, 11]];
        let check = |points: &[crate::Point]| {
            super::periodic_pairs(
                points,
                &surface,
                [[-0.5; 3], [0.5; 3]],
                [true, false, false],
            )
        };
        assert_eq!(check(&points).unwrap()[0].len(), 6);
        points[9][1] += 0.001;
        assert!(check(&points).unwrap_err().contains("cap node mismatch"));
        points[9][1] -= 0.001;
        points[9][0] -= 0.001;
        assert!(check(&points).unwrap_err().contains("cap node leaves"));
    }

    fn balance_test_tet(
        field: &impl super::ScalarField,
        upper: crate::Point,
        tolerance: f64,
        points: [crate::Point; 4],
    ) -> (usize, crate::Mesh) {
        let context = super::Context {
            workers: &crate::workers::Workers::new(1),
            field,
            constraints: None,
            halfspaces: None,
            halfspace_regions: None,
            size_field: None,
            background: None,
            #[cfg(feature = "experimental-quads")]
            linear_observer: None,
            options: super::Options {
                bounds: [[0.; 3], upper],
                geometry_tolerance: tolerance,
                ..Default::default()
            },
            center: 0.,
            scale: 1.,
            optimizer_length: 1.,
            invalid: std::sync::atomic::AtomicBool::new(false),
            gaps_resolved: false,
        };
        let mut mesh = crate::Mesh {
            points: points.to_vec(),
            tets: vec![[0, 1, 2, 3]],
            surface: crate::boundary(&[[0, 1, 2, 3]]).unwrap(),
        };
        let (moved, _) = super::balance_volume(&mut mesh, &context).unwrap();
        (moved, mesh)
    }

    #[test]
    fn balance_recovers_part_of_a_quality_limited_offset() {
        let balance = |curvature: f64| {
            let field =
                |p: crate::Point| p.iter().sum::<f64>() - 1.2 + curvature * p[2] * (p[2] - 0.49);
            // Only the apex can move, along the z axis.
            // The tet's quality peaks at height 1; the full offset overshoots.
            let points = [[0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 0.98]];
            let (moved, mesh) = balance_test_tet(&field, [1., 1., 2.], 0.5, points);
            assert_eq!(mesh.points[..3], points[..3]);
            let apex = mesh.points[3];
            assert_eq!(apex[..2], [0.; 2]);
            assert!(crate::quality(mesh.tets[0].map(|i| mesh.points[i])) >= crate::quality(points));
            (moved, apex[2])
        };
        let (moved, height) = balance(0.);
        assert_eq!(moved, 1);
        assert!((1.0..1.2).contains(&height));
        // Curvature leaves the edge-midpoint residuals unchanged but puts
        // the apex outside the wall. A partial outward move worsens its fit.
        assert_eq!(balance(1.), (0, 0.98));
    }

    #[test]
    fn partial_balance_leaves_room_for_a_neighbours_full_offset() {
        // One wall triangle. Its x and z vertices can each slide along
        // their own box edge, and the z vertex sorts first.
        let points = [[0.; 3], [0.8, 0., 0.], [0., 1., 0.], [0., 0., 0.95]];
        let center = [0.75, 0.7, 1.5];
        let sphere = |p| crate::norm(crate::sub(p, center)) - 1.68;
        let offset = [(1, 2), (2, 3), (3, 1)]
            .map(|(a, b)| -sphere(std::array::from_fn(|i| (points[a][i] + points[b][i]) / 2.)))
            .iter()
            .sum::<f64>()
            / 3.;
        // The x vertex can take the full offset while preserving quality.
        // The z vertex can only take part of it. Moving z first blocks x.
        let (_, mesh) = balance_test_tet(&sphere, [2., 1., 2.], 1., points);
        assert!((mesh.points[1][0] - (0.8 + offset)).abs() < 1e-8);
        assert!(crate::quality(mesh.tets[0].map(|i| mesh.points[i])) >= crate::quality(points));
    }

    #[test]
    fn periodic_cap_gradients_keep_the_physical_side() {
        use super::{Context, Options, ScalarField};
        use crate::geometry::Geometry;
        use std::sync::atomic::AtomicBool;

        struct Taper(bool);
        impl ScalarField for Taper {
            fn value(&self, p: crate::Point) -> f64 {
                p[0] * p[0] + p[1] * p[1] - 0.04 - 0.1 * p[2] * p[2]
            }
            fn gradient(&self, p: crate::Point) -> Option<crate::Point> {
                self.0.then_some([2. * p[0], 2. * p[1], -0.2 * p[2]])
            }
        }
        for analytical in [true, false] {
            let field = Taper(analytical);
            let context = Context {
                workers: &crate::workers::Workers::new(1),
                field: &field,
                constraints: None,
                halfspaces: None,
                halfspace_regions: None,
                size_field: None,
                background: None,
                #[cfg(feature = "experimental-quads")]
                linear_observer: None,
                options: Options {
                    bounds: [[-0.5; 3], [0.5; 3]],
                    periodic: [false, false, true],
                    ..Default::default()
                },
                center: 0.,
                scale: 1.,
                optimizer_length: 1.,
                invalid: AtomicBool::new(false),
                gaps_resolved: false,
            };
            let points = [[0.2, 0., -0.5], [0.2, 0., 0.5]];
            assert_eq!(context.value(points[0]), context.value(points[1]));
            for (p, batched) in points.into_iter().zip(context.gradients(&points)) {
                let expected = [0.4, 0., -0.2 * p[2]];
                for measured in [context.gradient(p), batched] {
                    for (value, target) in measured.into_iter().zip(expected) {
                        assert!(
                            (value - target).abs() < 1e-9,
                            "{measured:?} != {expected:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn periodic_seed_requires_both_bijective_nodes_and_matching_caps() {
        let mut mesh = crate::Mesh {
            points: vec![
                [-0.2, -0.2, -0.5],
                [0.2, -0.2, -0.5],
                [0.2, 0.2, -0.5],
                [-0.2, 0.2, -0.5],
                [-0.2, -0.2, 0.5],
                [0.2, -0.2, 0.5],
                [0.2, 0.2, 0.5],
                [-0.2, 0.2, 0.5],
            ],
            tets: Vec::new(),
            surface: vec![[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 7]],
        };
        let check = |mesh: &crate::Mesh| {
            super::periodic_pairs(
                &mesh.points,
                &mesh.surface,
                [[-0.5; 3], [0.5; 3]],
                [false, false, true],
            )
        };
        assert_eq!(check(&mesh).unwrap()[2].len(), 4);
        mesh.surface[2] = [4, 5, 7];
        mesh.surface[3] = [5, 6, 7];
        assert!(check(&mesh).unwrap_err().contains("triangle mismatch"));
        mesh.points[4][0] += 0.01;
        assert!(check(&mesh).unwrap_err().contains("node mismatch"));
    }

    #[test]
    fn complete_affine_trace_certificate_keeps_plane_multiplicities() {
        let planes = [
            [1., 0., 0.3, -0.35],
            [1., 0., -0.3, -0.35],
            [-1., 0., 0.3, -0.35],
            [-1., 0., -0.3, -0.35],
            [0., 1., 0., -0.2],
            [0., -1., 0., -0.2],
        ];
        let check = |p: &[[f64; 4]], b| super::periodic_affine_traces(p, b, [false, false, true]);
        assert!(check(&planes, [[-0.5; 3], [0.5; 3]]));
        assert!(!check(&planes, [[-0.5; 3], [0.6; 3]]));
        let mut wrong = planes;
        wrong[1] = wrong[0];
        assert!(!check(&wrong, [[-0.5; 3], [0.5; 3]]));
        wrong = planes;
        wrong[1][3] -= 0.01;
        assert!(!check(&wrong, [[-0.5; 3], [0.5; 3]]));
        wrong = planes;
        wrong[0][3] = f64::NAN;
        assert!(!check(&wrong, [[-0.5; 3], [0.5; 3]]));
    }

    #[test]
    fn complete_region_traces_preserve_conjunctions_and_branch_multiplicities() {
        let planes = [[1., 0., 0.3, -0.35], [1., -0., -0.3, -0.35]];
        let check = |groups: &[super::intersection::ConstraintMask]| {
            super::periodic_affine_region_traces(
                &planes,
                [[-0.5; 3], [0.5; 3]],
                [false, false, true],
                groups,
            )
        };
        assert!(super::periodic_affine_traces(
            &planes,
            [[-0.5; 3], [0.5; 3]],
            [false, false, true]
        ));
        assert!(check(&[3]));
        assert!(check(&[1, 2]));
        assert!(!check(&[1]));
        assert!(!check(&[1, 1, 2]));
        assert!(!check(&[]));
        assert!(!check(&[0]));
        assert!(!check(&[4]));
        let huge = [[0., 0., 1., 1e308], [0., 0., -1., 1e308]];
        assert!(!super::periodic_affine_region_traces(
            &huge,
            [[-0.5, -0.5, -1e308], [0.5, 0.5, 1e308]],
            [false, false, true],
            &[1, 2]
        ));
    }

    #[test]
    fn periodic_regions_cannot_skip_coupled_adaptation() {
        let planes = [[1., 0., 0.3, -0.35], [1., 0., -0.3, -0.35]];
        let result = super::generate_with_regions(
            &|p: crate::Point| p[0] - 0.3 * p[2].abs() - 0.35,
            None,
            super::Options {
                periodic: [false, false, true],
                ..Default::default()
            },
            Some(&planes),
            Some(&[1, 2]),
        );
        assert!(
            matches!(result, Err(crate::MeshingError::InvalidOptions(message))
            if message.contains("periodic regions need adaptation"))
        );
    }

    #[test]
    fn catches_vertex_pinches_even_when_all_edges_have_two_faces() {
        let surface = crate::boundary(&[[0, 1, 2, 3], [0, 4, 5, 6]]).unwrap();
        assert_eq!(nonmanifold_vertices(&surface, 7), vec![0]);
        let separated = crate::boundary(&[[0, 1, 2, 3], [4, 5, 6, 7]]).unwrap();
        assert!(nonmanifold_vertices(&separated, 8).is_empty());
    }
}

#[cfg(test)]
mod periodic_feature_research;
