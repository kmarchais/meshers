//! A set of solid particles as one scalar field.
//!
//! Each particle has its own field, negative inside: `|x - c| - r` for a sphere, a
//! trilinear interpolation of sampled values for a rigid instance of a level-set
//! grid. The field of the set is the minimum over the particles, so overlapping
//! particles form one solid.
//!
//! # What the spatial index guarantees
//!
//! Queries go through a uniform grid of candidate lists. The value returned is
//! exactly `min(f(x), reach)`, where `f` is the minimum over every particle and
//! `reach` is the largest bounding radius of a particle:
//!
//! - where `f(x) <= reach`, the value and the particle id are those of the full
//!   minimum, whatever the index looks like;
//! - elsewhere the value is `reach`, the id is [`NO_PARTICLE`] and the gradient is zero.
//!
//! This holds because a particle is listed in every index cell that lies within
//! `reach` of its bounding region, and a particle field is at least the distance to
//! that region. The tests check this against the full minimum taken without the
//! index.
use crate::{MeshingError, Point, dot, implicit::ScalarField, norm, sub};
use std::cmp::Ordering;
use std::sync::Arc;

/// Id reported where no particle gives the value: beyond the reach of every particle.
pub const NO_PARTICLE: u32 = u32::MAX;

fn invalid(message: impl Into<String>) -> MeshingError {
    MeshingError::InvalidOptions(message.into())
}

/// Storage order of the samples of a [`SampledGrid`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GridOrder {
    /// Sample `(i, j, k)` at index `(i * ny + j) * nz + k`: `k` runs fastest.
    KFastest,
    /// Sample `(i, j, k)` at index `i + nx * (j + ny * k)`: `i` runs fastest.
    IFastest,
}

/// Samples of a level set, kept in the precision they were given in.
#[derive(Clone, Debug)]
pub enum GridSamples {
    F32(Vec<f32>),
    F64(Vec<f64>),
}

impl GridSamples {
    fn count(&self) -> usize {
        match self {
            Self::F32(values) => values.len(),
            Self::F64(values) => values.len(),
        }
    }
    fn all_finite(&self) -> bool {
        match self {
            Self::F32(values) => values.iter().all(|v| v.is_finite()),
            Self::F64(values) => values.iter().all(|v| v.is_finite()),
        }
    }
}

/// A level set sampled on a regular grid in the local frame of a shape, negative
/// inside and interpolated trilinearly.
///
/// Outside the grid box the field is the value at the closest point of the box plus
/// the distance to the box. It is continuous there, and positive because every
/// sample on the faces of the grid must be positive: the shape lies strictly inside
/// its grid.
#[derive(Clone, Debug)]
pub struct SampledGrid {
    samples: GridSamples,
    order: GridOrder,
    dims: [usize; 3],
    origin: Point,
    spacing: Point,
}

impl SampledGrid {
    /// `dims` are samples per axis (each at least 2), `origin` is the local position
    /// of sample `(0, 0, 0)` and `spacing` the positive distance between samples.
    pub fn new(
        samples: GridSamples,
        order: GridOrder,
        dims: [usize; 3],
        origin: Point,
        spacing: Point,
    ) -> Result<Self, MeshingError> {
        if dims.iter().any(|&n| n < 2) {
            return Err(invalid("a sampled grid needs at least 2 samples per axis"));
        }
        let count = dims[0]
            .checked_mul(dims[1])
            .and_then(|n| n.checked_mul(dims[2]))
            .ok_or_else(|| invalid("sampled grid dimensions overflow"))?;
        if samples.count() != count {
            return Err(invalid(format!(
                "a {} x {} x {} grid needs {count} samples, got {}",
                dims[0],
                dims[1],
                dims[2],
                samples.count()
            )));
        }
        if origin.iter().chain(&spacing).any(|v| !v.is_finite()) || spacing.iter().any(|&h| h <= 0.)
        {
            return Err(invalid(
                "grid origin and spacing must be finite, and the spacing positive",
            ));
        }
        if !samples.all_finite() {
            return Err(invalid("grid samples must be finite"));
        }
        let grid = Self {
            samples,
            order,
            dims,
            origin,
            spacing,
        };
        if grid.upper().iter().any(|v| !v.is_finite()) {
            return Err(invalid("grid extent must be finite"));
        }
        for i in 0..dims[0] {
            for j in 0..dims[1] {
                for k in 0..dims[2] {
                    let boundary = i == 0
                        || j == 0
                        || k == 0
                        || i + 1 == dims[0]
                        || j + 1 == dims[1]
                        || k + 1 == dims[2];
                    if boundary && grid.sample(i, j, k) <= 0. {
                        return Err(invalid(
                            "samples on the faces of the grid must be positive: the shape must lie strictly inside its grid",
                        ));
                    }
                }
            }
        }
        Ok(grid)
    }

    pub fn dims(&self) -> [usize; 3] {
        self.dims
    }

    /// Local position of sample `(0, 0, 0)`.
    pub fn origin(&self) -> Point {
        self.origin
    }

    pub fn spacing(&self) -> Point {
        self.spacing
    }

    /// Local position of the last sample.
    pub fn upper(&self) -> Point {
        std::array::from_fn(|a| self.origin[a] + (self.dims[a] - 1) as f64 * self.spacing[a])
    }

    fn sample(&self, i: usize, j: usize, k: usize) -> f64 {
        let [nx, ny, nz] = self.dims;
        let index = match self.order {
            GridOrder::KFastest => (i * ny + j) * nz + k,
            GridOrder::IFastest => i + nx * (j + ny * k),
        };
        match &self.samples {
            GridSamples::F32(values) => f64::from(values[index]),
            GridSamples::F64(values) => values[index],
        }
    }

    /// Field at a point of the local frame.
    pub fn value(&self, local: Point) -> f64 {
        self.value_and_gradient(local).0
    }

    /// Field and its local gradient. The gradient is that of the trilinear
    /// interpolant, so it jumps across the faces of the grid cells.
    pub fn value_and_gradient(&self, local: Point) -> (f64, Point) {
        let mut cell = [0usize; 3];
        let mut t = [0.; 3];
        let mut outside = [0.; 3];
        for (a, &coordinate) in local.iter().enumerate() {
            let extent = (self.dims[a] - 1) as f64 * self.spacing[a];
            let x = coordinate - self.origin[a];
            if x.is_nan() {
                return (f64::NAN, [f64::NAN; 3]);
            }
            let inside = x.clamp(0., extent);
            outside[a] = x - inside;
            let s = inside / self.spacing[a];
            // The cast saturates, and the last cell also holds the upper face.
            let i = (s.floor() as usize).min(self.dims[a] - 2);
            cell[a] = i;
            t[a] = s - i as f64;
        }
        let corner =
            |di: usize, dj: usize, dk: usize| self.sample(cell[0] + di, cell[1] + dj, cell[2] + dk);
        let [u, v, w] = t;
        let (c000, c100) = (corner(0, 0, 0), corner(1, 0, 0));
        let (c010, c110) = (corner(0, 1, 0), corner(1, 1, 0));
        let (c001, c101) = (corner(0, 0, 1), corner(1, 0, 1));
        let (c011, c111) = (corner(0, 1, 1), corner(1, 1, 1));
        let c00 = c000 + u * (c100 - c000);
        let c10 = c010 + u * (c110 - c010);
        let c01 = c001 + u * (c101 - c001);
        let c11 = c011 + u * (c111 - c011);
        let c0 = c00 + v * (c10 - c00);
        let c1 = c01 + v * (c11 - c01);
        let mut value = c0 + w * (c1 - c0);
        let dx0 = (c100 - c000) + v * ((c110 - c010) - (c100 - c000));
        let dx1 = (c101 - c001) + v * ((c111 - c011) - (c101 - c001));
        let mut gradient = [
            (dx0 + w * (dx1 - dx0)) / self.spacing[0],
            ((c10 - c00) + w * ((c11 - c01) - (c10 - c00))) / self.spacing[1],
            (c1 - c0) / self.spacing[2],
        ];
        let distance = norm(outside);
        if distance > 0. {
            value += distance;
            // A clamped coordinate no longer moves the interpolant.
            for (g, &d) in gradient.iter_mut().zip(&outside) {
                if d != 0. {
                    *g = d / distance;
                }
            }
        }
        (value, gradient)
    }

    /// Radius of the sphere around the grid centre that holds the grid box.
    fn bounding_radius(&self) -> f64 {
        let upper = self.upper();
        0.5 * norm(sub(upper, self.origin))
    }
}

#[derive(Clone, Copy, Debug)]
struct Sphere {
    center: Point,
    radius: f64,
    id: u32,
}

#[derive(Clone, Copy, Debug)]
struct Instance {
    shape: u32,
    /// Row-major: `world = rotation * local + translation`.
    rotation: [[f64; 3]; 3],
    translation: Point,
    id: u32,
}

impl Instance {
    fn local_point(self, world: Point) -> Point {
        let d = sub(world, self.translation);
        std::array::from_fn(|c| {
            self.rotation[0][c] * d[0] + self.rotation[1][c] * d[1] + self.rotation[2][c] * d[2]
        })
    }
    fn world_vector(self, local: Point) -> Point {
        std::array::from_fn(|r| dot(self.rotation[r], local))
    }
    /// Axis-aligned box of the rotated grid box.
    fn bounds(self, grid: &SampledGrid) -> [Point; 2] {
        let upper = grid.upper();
        let half: Point = std::array::from_fn(|a| 0.5 * (upper[a] - grid.origin[a]));
        let middle: Point = std::array::from_fn(|a| 0.5 * (upper[a] + grid.origin[a]));
        let center: Point =
            std::array::from_fn(|r| dot(self.rotation[r], middle) + self.translation[r]);
        let reach: Point = std::array::from_fn(|r| {
            self.rotation[r][0].abs() * half[0]
                + self.rotation[r][1].abs() * half[1]
                + self.rotation[r][2].abs() * half[2]
        });
        [
            std::array::from_fn(|a| center[a] - reach[a]),
            std::array::from_fn(|a| center[a] + reach[a]),
        ]
    }
}

/// Collects particles, then builds an immutable [`ParticleSet`].
///
/// Building does not consume the builder: more particles can be added afterwards
/// without changing the sets already built.
#[derive(Clone, Debug, Default)]
pub struct ParticleSetBuilder {
    spheres: Vec<Sphere>,
    shapes: Vec<Arc<SampledGrid>>,
    instances: Vec<Instance>,
    periodic: Option<([Point; 2], [bool; 3])>,
}

impl ParticleSetBuilder {
    /// Number of particles added so far.
    pub fn len(&self) -> usize {
        self.spheres.len() + self.instances.len()
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Number of shapes registered with [`Self::add_shape`].
    pub fn shape_count(&self) -> usize {
        self.shapes.len()
    }

    /// Ids for `count` new particles: the given ones, or the insertion ranks across
    /// all add calls. Ids may repeat: particles that share an id are one body (a
    /// clump). No id is [`NO_PARTICLE`].
    fn new_ids(&self, ids: Option<&[u32]>, count: usize) -> Result<Vec<u32>, MeshingError> {
        let ids = match ids {
            Some(ids) => {
                if ids.len() != count {
                    return Err(invalid("one id per particle is required"));
                }
                ids.to_vec()
            }
            None => {
                let first = self.len();
                (0..count)
                    .map(|i| {
                        u32::try_from(first + i)
                            .ok()
                            .filter(|&id| id != NO_PARTICLE)
                            .ok_or_else(|| invalid("too many particles for 32-bit ids"))
                    })
                    .collect::<Result<Vec<u32>, MeshingError>>()?
            }
        };
        if ids.contains(&NO_PARTICLE) {
            return Err(invalid(format!("particle id {NO_PARTICLE} is reserved")));
        }
        Ok(ids)
    }

    /// Add spheres. `ids` gives one id per sphere, or `None` to number the particles
    /// in insertion order across all add calls. Ids may repeat: spheres that share
    /// an id form one body, which the field reports by that id. Nothing is added on
    /// error.
    pub fn add_spheres(
        &mut self,
        centers: &[Point],
        radii: &[f64],
        ids: Option<&[u32]>,
    ) -> Result<(), MeshingError> {
        if centers.len() != radii.len() {
            return Err(invalid("one radius per sphere centre is required"));
        }
        if centers.iter().flatten().any(|v| !v.is_finite())
            || radii.iter().any(|&r| !r.is_finite() || r <= 0.)
        {
            return Err(invalid(
                "sphere centres must be finite and radii finite and positive",
            ));
        }
        let ids = self.new_ids(ids, centers.len())?;
        self.spheres.extend(
            centers
                .iter()
                .zip(radii)
                .zip(&ids)
                .map(|((&center, &radius), &id)| Sphere { center, radius, id }),
        );
        Ok(())
    }

    /// Register a shape and return its index for [`Self::add_instances`].
    pub fn add_shape(&mut self, grid: SampledGrid) -> usize {
        self.shapes.push(Arc::new(grid));
        self.shapes.len() - 1
    }

    /// Add rigid instances of one shape: `world = rotation * local + translation`,
    /// with row-major orthonormal rotations. `ids` as in [`Self::add_spheres`].
    /// Nothing is added on error.
    pub fn add_instances(
        &mut self,
        shape: usize,
        rotations: &[[[f64; 3]; 3]],
        translations: &[Point],
        ids: Option<&[u32]>,
    ) -> Result<(), MeshingError> {
        if shape >= self.shapes.len() {
            return Err(invalid(format!("shape {shape} is not registered")));
        }
        let shape = u32::try_from(shape).map_err(|_| invalid("too many shapes"))?;
        if rotations.len() != translations.len() {
            return Err(invalid("one rotation per translation is required"));
        }
        if translations.iter().flatten().any(|v| !v.is_finite()) {
            return Err(invalid("instance translations must be finite"));
        }
        // A NaN entry fails the comparison too.
        let orthonormal = |rotation: &[[f64; 3]; 3]| {
            (0..3).all(|r| {
                (r..3).all(|c| {
                    let expected = if r == c { 1. } else { 0. };
                    (dot(rotation[r], rotation[c]) - expected).abs() <= 1e-6
                })
            })
        };
        if !rotations.iter().all(orthonormal) {
            return Err(invalid("instance rotations must be orthonormal"));
        }
        let ids = self.new_ids(ids, rotations.len())?;
        self.instances
            .extend(rotations.iter().zip(translations).zip(&ids).map(
                |((&rotation, &translation), &id)| Instance {
                    shape,
                    rotation,
                    translation,
                    id,
                },
            ));
        Ok(())
    }

    /// Repeat the particles along the flagged axes of a box. The field then has the
    /// period of the box on those axes, wherever it is evaluated.
    pub fn set_periodic(
        &mut self,
        bounds: [Point; 2],
        periodic: [bool; 3],
    ) -> Result<(), MeshingError> {
        let valid = (0..3).all(|a| {
            !periodic[a]
                || (bounds[0][a].is_finite()
                    && bounds[1][a].is_finite()
                    && bounds[1][a] > bounds[0][a]
                    && (bounds[1][a] - bounds[0][a]).is_finite())
        });
        if !valid {
            return Err(invalid(
                "a periodic axis needs finite bounds with a positive extent",
            ));
        }
        self.periodic = periodic.contains(&true).then_some((bounds, periodic));
        Ok(())
    }

    /// Translations that bring a particle with the given box within `reach` of the
    /// periodic box.
    fn shifts(&self, lo: Point, hi: Point, reach: f64) -> Result<Vec<Point>, MeshingError> {
        let Some((bounds, periodic)) = self.periodic else {
            return Ok(vec![[0.; 3]]);
        };
        let margin = reach * (1. + 1e-9);
        let mut steps: [Vec<f64>; 3] = [vec![0.], vec![0.], vec![0.]];
        for (a, axis_steps) in steps.iter_mut().enumerate() {
            if !periodic[a] {
                continue;
            }
            let length = bounds[1][a] - bounds[0][a];
            let first = ((bounds[0][a] - margin - hi[a]) / length).ceil();
            let last = ((bounds[1][a] + margin - lo[a]) / length)
                .floor()
                .max(first);
            if !first.is_finite() || !last.is_finite() || last - first > 64. {
                return Err(invalid(
                    "a particle and the reach span too many periods of the box",
                ));
            }
            *axis_steps = (0..=(last - first) as usize)
                .map(|k| (first + k as f64) * length)
                .collect();
        }
        let mut shifts = Vec::with_capacity(steps[0].len() * steps[1].len() * steps[2].len());
        for &x in &steps[0] {
            for &y in &steps[1] {
                for &z in &steps[2] {
                    shifts.push([x, y, z]);
                }
            }
        }
        Ok(shifts)
    }

    /// Build the field of the particles added so far, with its spatial index.
    pub fn build(&self) -> Result<ParticleSet, MeshingError> {
        if self.is_empty() {
            return Err(invalid("a particle set needs at least one particle"));
        }
        let largest = self
            .spheres
            .iter()
            .map(|sphere| sphere.radius)
            .chain(
                self.instances
                    .iter()
                    .map(|instance| self.shapes[instance.shape as usize].bounding_radius()),
            )
            .fold(0f64, f64::max);
        let reach = largest;
        if !reach.is_finite() || reach <= 0. {
            return Err(invalid("the reach must be finite and positive"));
        }
        let mut spheres = Vec::with_capacity(self.spheres.len());
        for sphere in &self.spheres {
            let lo = sphere.center.map(|c| c - sphere.radius);
            let hi = sphere.center.map(|c| c + sphere.radius);
            for shift in self.shifts(lo, hi, reach)? {
                spheres.push(Sphere {
                    center: std::array::from_fn(|a| sphere.center[a] + shift[a]),
                    ..*sphere
                });
            }
        }
        let mut instances = Vec::with_capacity(self.instances.len());
        for instance in &self.instances {
            let [lo, hi] = instance.bounds(&self.shapes[instance.shape as usize]);
            for shift in self.shifts(lo, hi, reach)? {
                instances.push(Instance {
                    translation: std::array::from_fn(|a| instance.translation[a] + shift[a]),
                    ..*instance
                });
            }
        }
        ParticleSet::assemble(
            spheres,
            instances,
            self.shapes.clone(),
            reach,
            self.periodic,
            self.len(),
        )
    }
}

/// The field of a particle packing: the minimum of the particle fields, capped at
/// the reach. See the module documentation for the guarantee.
#[derive(Clone, Debug)]
pub struct ParticleSet {
    /// Particles and their periodic images; an image keeps the id of its particle.
    spheres: Vec<Sphere>,
    instances: Vec<Instance>,
    shapes: Vec<Arc<SampledGrid>>,
    reach: f64,
    periodic: Option<([Point; 2], [bool; 3])>,
    particles: usize,
    /// Uniform index grid: lower corner, cubic cell size and cells per axis.
    lower: Point,
    cell: f64,
    dims: [usize; 3],
    /// Slack of the cell tests, covering rounding in the cell coordinates.
    slack: f64,
    /// Candidates of cell `c` are `items[starts[c]..starts[c + 1]]`. An item below
    /// `spheres.len()` is a sphere, the others are instances.
    starts: Vec<usize>,
    items: Vec<u32>,
}

impl ParticleSet {
    fn assemble(
        spheres: Vec<Sphere>,
        instances: Vec<Instance>,
        shapes: Vec<Arc<SampledGrid>>,
        reach: f64,
        periodic: Option<([Point; 2], [bool; 3])>,
        particles: usize,
    ) -> Result<Self, MeshingError> {
        let count = spheres.len() + instances.len();
        if u32::try_from(count).is_err() {
            return Err(invalid("too many particles and periodic images"));
        }
        // Bounding regions enlarged by the reach: a particle can give a value below
        // the reach only inside its enlarged region.
        let boxes: Vec<[Point; 2]> = spheres
            .iter()
            .map(|sphere| {
                [
                    sphere.center.map(|c| c - sphere.radius - reach),
                    sphere.center.map(|c| c + sphere.radius + reach),
                ]
            })
            .chain(instances.iter().map(|instance| {
                let [lo, hi] = instance.bounds(&shapes[instance.shape as usize]);
                [lo.map(|v| v - reach), hi.map(|v| v + reach)]
            }))
            .collect();
        let mut lower = [f64::INFINITY; 3];
        let mut upper = [f64::NEG_INFINITY; 3];
        let mut mean_side = 0.;
        let mut largest_side = 0f64;
        for [lo, hi] in &boxes {
            let mut side = 0f64;
            for a in 0..3 {
                lower[a] = lower[a].min(lo[a]);
                upper[a] = upper[a].max(hi[a]);
                side = side.max(hi[a] - lo[a]);
            }
            mean_side += side;
            largest_side = largest_side.max(side);
        }
        mean_side /= count as f64;
        if lower.iter().chain(&upper).any(|v| !v.is_finite()) || !mean_side.is_finite() {
            return Err(invalid("particle coordinates are out of range"));
        }
        let scale = lower
            .iter()
            .chain(&upper)
            .fold(0f64, |scale, v| scale.max(v.abs()));
        let extent: Point = std::array::from_fn(|a| upper[a] - lower[a]);
        let mut set = Self {
            spheres,
            instances,
            shapes,
            reach,
            periodic,
            particles,
            lower,
            cell: mean_side / 3.,
            dims: [1; 3],
            slack: 0.,
            starts: Vec::new(),
            items: Vec::new(),
        };
        // Memory stays proportional to the particle count: few cells in a sparse
        // set, and larger cells when a few large particles would fill many lists.
        let cell_limit = (8 * count).max(4096) as f64;
        let entry_limit = 64 * count + (1 << 20);
        let mut counts = Vec::new();
        let mut settled = false;
        for _ in 0..256 {
            let cells = extent.map(|e| (e / set.cell).ceil().max(1.));
            let total = cells[0] * cells[1] * cells[2];
            if total > cell_limit {
                set.cell *= (total / cell_limit).cbrt() * 1.001;
                continue;
            }
            set.dims = cells.map(|n| n as usize);
            set.slack = 1e-6 * set.cell + 1e-12 * scale;
            counts.clear();
            counts.resize(set.dims[0] * set.dims[1] * set.dims[2] + 1, 0usize);
            for (item, bounds) in boxes.iter().enumerate() {
                set.cells_of(item, bounds, |cell| counts[cell + 1] += 1);
            }
            let entries: usize = counts.iter().sum();
            if entries <= entry_limit || set.cell >= largest_side {
                settled = true;
                break;
            }
            set.cell *= 1.5;
        }
        if !settled {
            // One cell listing every particle is always a valid index.
            set.cell = extent.iter().fold(mean_side, |cell, &e| cell.max(e));
            set.dims = [1; 3];
            set.slack = 1e-6 * set.cell + 1e-12 * scale;
            counts.clear();
            counts.resize(2, 0);
            counts[1] = count;
        }
        for cell in 1..counts.len() {
            counts[cell] += counts[cell - 1];
        }
        let mut next = counts.clone();
        let mut items = vec![0u32; counts[counts.len() - 1]];
        for (item, bounds) in boxes.iter().enumerate() {
            set.cells_of(item, bounds, |cell| {
                items[next[cell]] = item as u32;
                next[cell] += 1;
            });
        }
        set.starts = counts;
        set.items = items;
        Ok(set)
    }

    /// Index of the cell holding coordinate `x` on `axis`, clamped to the grid.
    fn coordinate(&self, x: f64, axis: usize) -> usize {
        (((x - self.lower[axis]) / self.cell).floor().max(0.) as usize).min(self.dims[axis] - 1)
    }

    /// Whether `item` can give a value below the reach somewhere in a cell.
    fn reaches(&self, item: usize, cell: [usize; 3]) -> bool {
        // Instances are listed in every cell their enlarged box overlaps.
        let Some(sphere) = self.spheres.get(item) else {
            return true;
        };
        let mut squared = 0.;
        for (a, &c) in sphere.center.iter().enumerate() {
            let lo = self.lower[a] + cell[a] as f64 * self.cell;
            let d = (lo - c).max(c - lo - self.cell).max(0.);
            squared += d * d;
        }
        let limit = sphere.radius + self.reach + self.slack;
        squared <= limit * limit
    }

    /// Visit the cells where `item` is a candidate.
    fn cells_of(&self, item: usize, bounds: &[Point; 2], mut visit: impl FnMut(usize)) {
        let lo: [usize; 3] = std::array::from_fn(|a| self.coordinate(bounds[0][a], a));
        let hi: [usize; 3] = std::array::from_fn(|a| self.coordinate(bounds[1][a], a));
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    if self.reaches(item, [i, j, k]) {
                        visit((i * self.dims[1] + j) * self.dims[2] + k);
                    }
                }
            }
        }
    }

    fn candidates(&self, p: Point) -> &[u32] {
        let mut index = 0;
        for (a, &x) in p.iter().enumerate() {
            let s = (x - self.lower[a]) / self.cell;
            // A NaN coordinate is in no cell.
            if !(0. ..=self.dims[a] as f64).contains(&s) {
                return &[];
            }
            index = index * self.dims[a] + (s as usize).min(self.dims[a] - 1);
        }
        &self.items[self.starts[index]..self.starts[index + 1]]
    }

    /// Bring a point into the periodic box along the periodic axes.
    fn wrap(&self, mut p: Point) -> Point {
        if let Some((bounds, periodic)) = &self.periodic {
            for (a, x) in p.iter_mut().enumerate() {
                if periodic[a] && !(bounds[0][a]..=bounds[1][a]).contains(x) {
                    let length = bounds[1][a] - bounds[0][a];
                    *x -= ((*x - bounds[0][a]) / length).floor() * length;
                }
            }
        }
        p
    }

    #[cfg(test)]
    fn item_count(&self) -> usize {
        self.spheres.len() + self.instances.len()
    }

    fn item_id(&self, item: usize) -> u32 {
        match self.spheres.get(item) {
            Some(sphere) => sphere.id,
            None => self.instances[item - self.spheres.len()].id,
        }
    }

    fn item_value(&self, item: usize, p: Point) -> f64 {
        match self.spheres.get(item) {
            Some(sphere) => norm(sub(p, sphere.center)) - sphere.radius,
            None => {
                let instance = self.instances[item - self.spheres.len()];
                self.shapes[instance.shape as usize].value(instance.local_point(p))
            }
        }
    }

    fn item_gradient(&self, item: usize, p: Point) -> Point {
        match self.spheres.get(item) {
            Some(sphere) => {
                let d = sub(p, sphere.center);
                let length = norm(d);
                if length > 0. {
                    d.map(|v| v / length)
                } else {
                    [0.; 3]
                }
            }
            None => {
                let instance = self.instances[item - self.spheres.len()];
                let (_, gradient) = self.shapes[instance.shape as usize]
                    .value_and_gradient(instance.local_point(p));
                instance.world_vector(gradient)
            }
        }
    }

    /// Lowest candidate at a wrapped point: its value and item, or infinity.
    ///
    /// Equal values go to the lower id, then to the item added first (candidates
    /// are listed in item order), so the result does not depend on the index.
    fn lowest(&self, p: Point) -> (f64, usize) {
        let mut best = (f64::INFINITY, usize::MAX);
        for &item in self.candidates(p) {
            let item = item as usize;
            let value = self.item_value(item, p);
            let better = match value.partial_cmp(&best.0) {
                Some(Ordering::Less) => true,
                Some(Ordering::Equal) => {
                    best.1 != usize::MAX && self.item_id(item) < self.item_id(best.1)
                }
                _ => false,
            };
            if better {
                best = (value, item);
            }
        }
        best
    }

    /// Number of particles, without their periodic images.
    pub fn len(&self) -> usize {
        self.particles
    }

    pub fn is_empty(&self) -> bool {
        self.particles == 0
    }

    /// Distance below which values and ids are those of the full minimum.
    pub fn reach(&self) -> f64 {
        self.reach
    }

    /// Value of the field and id of the particle giving it. Beyond the reach the
    /// value is the reach and the id is [`NO_PARTICLE`].
    pub fn nearest(&self, point: Point) -> (f64, u32) {
        if point.iter().any(|v| v.is_nan()) {
            return (f64::NAN, NO_PARTICLE);
        }
        let (value, item) = self.lowest(self.wrap(point));
        if value <= self.reach {
            (value, self.item_id(item))
        } else {
            (self.reach, NO_PARTICLE)
        }
    }

    /// [`Self::nearest`] for many points.
    pub fn nearest_batch(&self, points: &[Point]) -> (Vec<f64>, Vec<u32>) {
        points.iter().map(|&point| self.nearest(point)).unzip()
    }

    /// Full minimum over every particle and image, without the index and without
    /// the cap at the reach. Cost grows with the particle count: for verification.
    #[cfg(test)]
    pub(crate) fn brute_force(&self, point: Point) -> (f64, u32) {
        let p = self.wrap(point);
        let mut best = (f64::INFINITY, NO_PARTICLE);
        for item in 0..self.item_count() {
            let (value, id) = (self.item_value(item, p), self.item_id(item));
            // Equal values go to the lower id, as in the index.
            let better = match value.partial_cmp(&best.0) {
                Some(Ordering::Less) => true,
                Some(Ordering::Equal) => best.1 != NO_PARTICLE && id < best.1,
                _ => false,
            };
            if better {
                best = (value, id);
            }
        }
        best
    }

    fn evaluate(&self, point: Point) -> (f64, Point) {
        if point.iter().any(|v| v.is_nan()) {
            return (f64::NAN, [f64::NAN; 3]);
        }
        let p = self.wrap(point);
        let (value, item) = self.lowest(p);
        if value <= self.reach {
            (value, self.item_gradient(item, p))
        } else {
            (self.reach, [0.; 3])
        }
    }
}

impl ScalarField for ParticleSet {
    fn value(&self, point: Point) -> f64 {
        self.nearest(point).0
    }
    fn gradients(&self, points: &[Point]) -> Vec<Option<Point>> {
        points
            .iter()
            .map(|&point| Some(self.evaluate(point).1))
            .collect()
    }
    fn values(&self, points: &[Point]) -> Vec<f64> {
        points.iter().map(|&point| self.nearest(point).0).collect()
    }
    fn gradient(&self, point: Point) -> Option<Point> {
        Some(self.evaluate(point).1)
    }
    fn value_and_gradient(&self, point: Point) -> (f64, Option<Point>) {
        let (value, gradient) = self.evaluate(point);
        (value, Some(gradient))
    }
    fn values_and_gradients(&self, points: &[Point]) -> (Vec<f64>, Vec<Option<Point>>) {
        points
            .iter()
            .map(|&point| {
                let (value, gradient) = self.evaluate(point);
                (value, Some(gradient))
            })
            .unzip()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// SplitMix64, so the tests need no random number crate.
    struct Random(u64);
    impl Random {
        fn unit(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            (z >> 11) as f64 / (1u64 << 53) as f64
        }
        fn point(&mut self, lo: f64, hi: f64) -> Point {
            std::array::from_fn(|_| lo + (hi - lo) * self.unit())
        }
    }

    fn spheres(centers: &[Point], radii: &[f64]) -> ParticleSet {
        let mut builder = ParticleSetBuilder::default();
        builder.add_spheres(centers, radii, None).unwrap();
        builder.build().unwrap()
    }

    /// A sphere of radius `radius` around `center`, sampled as a signed distance.
    fn sphere_grid(order: GridOrder, single: bool, center: Point, radius: f64) -> SampledGrid {
        let n = 33;
        let h = 2. / (n - 1) as f64;
        let value = |i: usize, j: usize, k: usize| {
            let p = [-1. + i as f64 * h, -1. + j as f64 * h, -1. + k as f64 * h];
            norm(sub(p, center)) - radius
        };
        let mut values = vec![0.; n * n * n];
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    let index = match order {
                        GridOrder::KFastest => (i * n + j) * n + k,
                        GridOrder::IFastest => i + n * (j + n * k),
                    };
                    values[index] = value(i, j, k);
                }
            }
        }
        let samples = if single {
            GridSamples::F32(values.iter().map(|&v| v as f32).collect())
        } else {
            GridSamples::F64(values)
        };
        SampledGrid::new(samples, order, [n; 3], [-1.; 3], [h; 3]).unwrap()
    }

    #[test]
    fn sphere_value_gradient_and_id_are_analytic() {
        let set = spheres(&[[1., 2., 3.]], &[0.5]);
        let p = [1., 2., 3.75];
        assert_eq!(set.nearest(p), (0.25, 0));
        assert_eq!(set.value_and_gradient(p), (0.25, Some([0., 0., 1.])));
        assert_eq!(set.value([1., 2., 3.]), -0.5);
        // The centre has no direction.
        assert_eq!(set.gradient([1., 2., 3.]), Some([0.; 3]));
        let (values, gradients) = set.values_and_gradients(&[p, [1., 2.25, 3.]]);
        assert_eq!(values, vec![0.25, -0.25]);
        assert_eq!(gradients, vec![Some([0., 0., 1.]), Some([0., 1., 0.])]);
        assert_eq!(set.values(&[p]), vec![0.25]);
        assert_eq!(set.gradients(&[p]), vec![Some([0., 0., 1.])]);
        assert!(set.value([f64::NAN, 0., 0.]).is_nan());
    }

    #[test]
    fn overlapping_spheres_take_the_minimum() {
        let mut builder = ParticleSetBuilder::default();
        builder
            .add_spheres(&[[0.; 3], [1.5, 0., 0.]], &[1., 1.], Some(&[7, 3]))
            .unwrap();
        let set = builder.build().unwrap();
        assert_eq!(set.len(), 2);
        assert_eq!(set.nearest([0.25, 0., 0.]), (-0.75, 7));
        assert_eq!(set.nearest([1.25, 0., 0.]), (-0.75, 3));
        // On the plane between the centres both fields are equal: the crease of the
        // union. The tie goes to the lower id, not to the sphere added first.
        let crease = [0.75, 0., 0.];
        assert_eq!(set.nearest(crease), (-0.25, 3));
        assert_eq!(set.brute_force(crease), (-0.25, 3));
    }

    #[test]
    fn values_are_capped_at_the_reach() {
        let set = spheres(&[[0.; 3]], &[0.5]);
        assert_eq!(set.reach(), 0.5);
        // Exact up to the reach, constant beyond.
        assert_eq!(set.nearest([0.75, 0., 0.]), (0.25, 0));
        assert_eq!(set.nearest([4., 0., 0.]), (0.5, NO_PARTICLE));
        assert_eq!(set.value_and_gradient([4., 0., 0.]), (0.5, Some([0.; 3])));
        assert_eq!(set.nearest([1e6, -1e6, 0.]), (0.5, NO_PARTICLE));
    }

    #[test]
    fn index_matches_brute_force_within_the_reach() {
        let mut random = Random(7);
        let count = 400;
        let centers: Vec<Point> = (0..count).map(|_| random.point(0., 4.)).collect();
        // Mixed sizes, with one particle much larger than the others.
        let mut radii: Vec<f64> = (0..count).map(|_| 0.05 + 0.2 * random.unit()).collect();
        radii[17] = 1.1;
        let set = spheres(&centers, &radii);
        let reach = set.reach();
        let mut within = 0;
        for _ in 0..4000 {
            let p = random.point(-1., 5.);
            let (exact, id) = set.brute_force(p);
            let (value, found) = set.nearest(p);
            assert_eq!(value, exact.min(reach), "at {p:?}");
            if exact < reach {
                within += 1;
                assert_eq!(found, id, "at {p:?}");
                // Ids are insertion ranks here: the gradient points away from
                // the centre of the particle that gives the minimum.
                let d = sub(p, centers[id as usize]);
                let radial = d.map(|v| v / norm(d));
                let gradient = set.gradient(p).unwrap();
                assert!(norm(sub(gradient, radial)) < 1e-12, "at {p:?}");
            } else {
                assert_eq!(found, NO_PARTICLE);
            }
        }
        assert!(within > 100, "{within} samples within the reach");
    }

    #[test]
    fn sampled_grid_reproduces_a_linear_field_in_both_orders() {
        let linear = |p: Point| 4. + 0.5 * p[0] - 0.25 * p[1] + 0.125 * p[2];
        let dims = [3, 4, 5];
        let origin = [-1., 0., 1.];
        let spacing = [0.5, 0.25, 0.125];
        let point = |i: usize, j: usize, k: usize| -> Point {
            [
                origin[0] + i as f64 * spacing[0],
                origin[1] + j as f64 * spacing[1],
                origin[2] + k as f64 * spacing[2],
            ]
        };
        let mut k_fastest = Vec::new();
        for i in 0..dims[0] {
            for j in 0..dims[1] {
                for k in 0..dims[2] {
                    k_fastest.push(linear(point(i, j, k)));
                }
            }
        }
        let mut i_fastest = Vec::new();
        for k in 0..dims[2] {
            for j in 0..dims[1] {
                for i in 0..dims[0] {
                    i_fastest.push(linear(point(i, j, k)));
                }
            }
        }
        let single: Vec<f32> = k_fastest.iter().map(|&v| v as f32).collect();
        let grids = [
            SampledGrid::new(
                GridSamples::F64(k_fastest),
                GridOrder::KFastest,
                dims,
                origin,
                spacing,
            )
            .unwrap(),
            SampledGrid::new(
                GridSamples::F64(i_fastest),
                GridOrder::IFastest,
                dims,
                origin,
                spacing,
            )
            .unwrap(),
            SampledGrid::new(
                GridSamples::F32(single),
                GridOrder::KFastest,
                dims,
                origin,
                spacing,
            )
            .unwrap(),
        ];
        let mut random = Random(3);
        for _ in 0..200 {
            let p: Point = std::array::from_fn(|a| {
                origin[a] + random.unit() * (dims[a] - 1) as f64 * spacing[a]
            });
            for grid in &grids {
                let (value, gradient) = grid.value_and_gradient(p);
                assert!((value - linear(p)).abs() < 1e-6, "{value} at {p:?}");
                for (g, expected) in gradient.iter().zip([0.5, -0.25, 0.125]) {
                    assert!((g - expected).abs() < 1e-5, "{gradient:?}");
                }
            }
            assert!((grids[0].value(p) - grids[1].value(p)).abs() < 1e-13);
        }
    }

    #[test]
    fn sampled_grid_extends_by_the_distance_to_its_box() {
        let grid = SampledGrid::new(
            GridSamples::F64(vec![1.; 8]),
            GridOrder::KFastest,
            [2; 3],
            [0.; 3],
            [1.; 3],
        )
        .unwrap();
        assert_eq!(grid.upper(), [1.; 3]);
        assert_eq!(grid.value([0.5, 0.5, 0.5]), 1.);
        // Continuous across a face, then growing with the distance.
        assert_eq!(grid.value([1., 0.5, 0.5]), 1.);
        assert_eq!(grid.value_and_gradient([3., 0.5, 0.5]), (3., [1., 0., 0.]));
        // Off a corner: the distance to the corner, along the diagonal.
        let (value, gradient) = grid.value_and_gradient([4., 5., 1.]);
        assert_eq!(value, 1. + 5.);
        assert_eq!(gradient, [0.6, 0.8, 0.]);
        assert!(grid.value([f64::NAN, 0., 0.]).is_nan());
    }

    #[test]
    fn sampled_grid_rejects_bad_input() {
        let grid = |samples: Vec<f64>, dims: [usize; 3], spacing: Point| {
            SampledGrid::new(
                GridSamples::F64(samples),
                GridOrder::KFastest,
                dims,
                [0.; 3],
                spacing,
            )
        };
        assert!(grid(vec![1.; 8], [2; 3], [1.; 3]).is_ok());
        assert!(grid(vec![1.; 7], [2; 3], [1.; 3]).is_err());
        assert!(grid(vec![1.; 4], [1, 2, 2], [1.; 3]).is_err());
        assert!(grid(vec![1.; 8], [2; 3], [1., 0., 1.]).is_err());
        assert!(grid(vec![f64::NAN; 8], [2; 3], [1.; 3]).is_err());
        // The shape reaches a face of its grid.
        let mut touching = vec![1.; 27];
        touching[0] = -0.1;
        assert!(grid(touching, [3; 3], [1.; 3]).is_err());
        // Negative inside only: accepted.
        let mut inside = vec![1.; 27];
        inside[13] = -0.5;
        assert!(grid(inside, [3; 3], [1.; 3]).is_ok());
    }

    #[test]
    fn rigid_instances_follow_rotation_and_translation() {
        // The shape is a sphere of radius 0.4 centred at (0.3, 0, 0) in its frame.
        let local = [0.3, 0., 0.];
        // A quarter turn about z maps local x to world y.
        let rotation = [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]];
        let translation = [5., 6., 7.];
        let world = [5., 6.3, 7.];
        for order in [GridOrder::KFastest, GridOrder::IFastest] {
            for single in [false, true] {
                let mut builder = ParticleSetBuilder::default();
                let shape = builder.add_shape(sphere_grid(order, single, local, 0.4));
                assert_eq!(shape, 0);
                builder
                    .add_instances(shape, &[rotation], &[translation], Some(&[42]))
                    .unwrap();
                let set = builder.build().unwrap();
                let mut random = Random(11);
                for _ in 0..300 {
                    let p: Point = std::array::from_fn(|a| world[a] + 1.2 * (random.unit() - 0.5));
                    let exact = norm(sub(p, world)) - 0.4;
                    let (value, id) = set.nearest(p);
                    assert_eq!(id, 42);
                    // Trilinear interpolation of a distance on a grid of spacing 1/16:
                    // the error is about h^2 / (4 rho) at a distance rho from the
                    // centre, and up to a cell diagonal at the centre itself.
                    assert!((value - exact).abs() < 0.11, "{value} vs {exact} at {p:?}");
                    if exact.abs() < 0.1 {
                        assert!((value - exact).abs() < 6e-3, "{value} vs {exact} at {p:?}");
                        let gradient = set.gradient(p).unwrap();
                        let radial = sub(p, world).map(|v| v / norm(sub(p, world)));
                        assert!(dot(gradient, radial) > 0.9, "{gradient:?} at {p:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn instance_outside_its_grid_stays_positive() {
        let mut builder = ParticleSetBuilder::default();
        let shape = builder.add_shape(sphere_grid(GridOrder::KFastest, false, [0.; 3], 0.5));
        let identity = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        builder
            .add_instances(shape, &[identity], &[[0.; 3]], None)
            .unwrap();
        let set = builder.build().unwrap();
        // On the grid face x = 1 the sample is the distance 0.5; one unit further
        // out the extension adds the distance to the box.
        let (value, id) = set.nearest([2., 0., 0.]);
        assert_eq!(id, 0);
        assert!((value - 1.5).abs() < 1e-12, "{value}");
        // The clamped axis follows the distance to the box; the others keep the
        // one-sided slope of the interpolant on the face.
        let gradient = set.gradient([2., 0., 0.]).unwrap();
        assert_eq!(gradient[0], 1.);
        assert!(
            gradient[1].abs() < 0.05 && gradient[2].abs() < 0.05,
            "{gradient:?}"
        );
    }

    #[test]
    fn periodic_images_act_across_the_box() {
        let bounds = [[0.; 3], [1., 2., 4.]];
        let mut builder = ParticleSetBuilder::default();
        // One sphere crossing the upper x face, one inside the box.
        builder
            .add_spheres(&[[0.95, 1., 2.], [0.5, 0.25, 2.]], &[0.2, 0.2], None)
            .unwrap();
        builder.set_periodic(bounds, [true, true, false]).unwrap();
        let set = builder.build().unwrap();
        assert_eq!(set.len(), 2);
        // Through the image at x = -0.05.
        let (value, id) = set.nearest([0.05, 1., 2.]);
        assert_eq!(id, 0);
        assert!((value + 0.1).abs() < 1e-12, "{value}");
        // Through the image of the second sphere at y = 2.25.
        let (value, id) = set.nearest([0.5, 1.95, 2.]);
        assert_eq!(id, 1);
        assert!((value - 0.1).abs() < 1e-12, "{value}");
        // Opposite faces carry the same trace, and the field repeats outside.
        let mut random = Random(5);
        for _ in 0..500 {
            let p = [0., 2. * random.unit(), 4. * random.unit()];
            let q = [1., p[1], p[2]];
            assert!((set.value(p) - set.value(q)).abs() < 1e-12);
            let p = [random.unit(), 0., 4. * random.unit()];
            let q = [p[0], 2., p[2]];
            assert!((set.value(p) - set.value(q)).abs() < 1e-12);
            let inside = [random.unit(), 2. * random.unit(), 4. * random.unit()];
            let shifted = [inside[0] - 3., inside[1] + 4., inside[2]];
            assert!((set.value(inside) - set.value(shifted)).abs() < 1e-9);
            let (exact, id) = set.brute_force(inside);
            let (value, found) = set.nearest(inside);
            assert_eq!(value, exact.min(set.reach()));
            if exact < set.reach() {
                assert_eq!(found, id);
            }
        }
        // The non-periodic axis has no image.
        assert_eq!(set.nearest([0.5, 0.25, 5.9]), (0.2, NO_PARTICLE));
    }

    #[test]
    fn builder_validates_and_numbers_particles() {
        let mut builder = ParticleSetBuilder::default();
        assert!(builder.build().is_err());
        assert!(builder.add_spheres(&[[0.; 3]], &[0.], None).is_err());
        assert!(builder.add_spheres(&[[0.; 3]], &[-1.], None).is_err());
        assert!(builder.add_spheres(&[[f64::NAN; 3]], &[1.], None).is_err());
        assert!(builder.add_spheres(&[[0.; 3]], &[1., 2.], None).is_err());
        assert!(
            builder
                .add_spheres(&[[0.; 3]], &[1.], Some(&[NO_PARTICLE]))
                .is_err()
        );
        assert!(builder.is_empty());
        builder
            .add_spheres(&[[0.; 3], [9., 0., 0.]], &[1., 1.], None)
            .unwrap();
        // Automatic ids continue across calls.
        builder.add_spheres(&[[0., 9., 0.]], &[1.], None).unwrap();
        assert_eq!(builder.len(), 3);
        let set = builder.build().unwrap();
        assert_eq!(set.nearest([9., 0., 0.]).1, 1);
        assert_eq!(set.nearest([0., 9., 0.]).1, 2);
        let skewed = [[1., 0.5, 0.], [0., 1., 0.], [0., 0., 1.]];
        let identity = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        assert!(
            builder
                .add_instances(0, &[identity], &[[0.; 3]], None)
                .is_err()
        );
        let shape = builder.add_shape(sphere_grid(GridOrder::KFastest, false, [0.; 3], 0.5));
        assert_eq!(builder.shape_count(), 1);
        assert!(
            builder
                .add_instances(shape, &[skewed], &[[0.; 3]], None)
                .is_err()
        );
        assert!(
            builder
                .add_instances(shape, &[identity], &[[20., 0., 0.]], None)
                .is_ok()
        );
        assert_eq!(builder.build().unwrap().nearest([20., 0., 0.]).1, 3);
        // Ids may repeat, within a call and across calls: those particles are one
        // body. NO_PARTICLE stays refused, and nothing is added on error.
        builder
            .add_spheres(&[[0., 0., 30.], [0., 0., 32.]], &[1., 1.], Some(&[7, 7]))
            .unwrap();
        builder
            .add_instances(shape, &[identity], &[[0., 0., 34.]], Some(&[7]))
            .unwrap();
        assert!(
            builder
                .add_spheres(&[[0.; 3], [1.; 3]], &[1., 1.], Some(&[7, NO_PARTICLE]))
                .is_err()
        );
        assert_eq!(builder.len(), 7);
        let clump = builder.build().unwrap();
        for z in [30., 32., 34.] {
            assert_eq!(clump.nearest([0., 0., z]).1, 7);
        }
        assert!(
            builder
                .set_periodic([[0.; 3], [0., 1., 1.]], [true, false, false])
                .is_err()
        );
        // The earlier set is unchanged by what was added after it was built.
        assert_eq!(set.len(), 3);
    }
}
