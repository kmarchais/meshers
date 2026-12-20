//! Finite round struts with a compact blend at junctions.
use crate::{
    MeshingError, Point,
    bvh::{Tree, closest_on_segment},
    dot,
    implicit::ScalarField,
    sub,
};

/// Negative inside a network of round, optionally tapered segments. For signed capsule
/// distances d and blend width b, use b - sqrt(sum(max(b-d, 0)^2)) wherever
/// a term contributes. A lone strut retains its radius. Outside the blend
/// use the minimum distance, capped at max(radius, b).
///
/// Supply periodic images that reach the meshing box as separate segments.
/// Coincident segments contribute separately when blending.
#[derive(Debug, Clone)]
pub struct StrutField {
    segments: Vec<[Point; 2]>,
    tree: Tree,
    radius: f64,
    radii: Vec<[f64; 2]>,
    blend: f64,
    reach2: f64,
}

impl StrutField {
    /// Build the spatial index once for all sampling and optimization passes.
    pub fn new(segments: Vec<[Point; 2]>, radius: f64, blend: f64) -> Result<Self, MeshingError> {
        let radii = vec![[radius; 2]; segments.len()];
        Self::graded(segments, radii, blend)
    }

    /// Each segment sweeps a ball whose radius varies linearly between endpoints.
    pub fn graded(
        segments: Vec<[Point; 2]>,
        radii: Vec<[f64; 2]>,
        blend: f64,
    ) -> Result<Self, MeshingError> {
        if radii.len() != segments.len()
            || radii.iter().flatten().any(|r| !r.is_finite() || *r <= 0.)
        {
            return Err(MeshingError::InvalidOptions(
                "expected two positive finite radii per segment".into(),
            ));
        }
        let radius = radii.iter().flatten().copied().fold(0., f64::max);
        let reach2 = (radius + radius.max(blend)).powi(2);
        if !radius.is_finite()
            || radius <= 0.
            || !blend.is_finite()
            || blend < 0.
            || !reach2.is_finite()
            || reach2 == 0.
        {
            return Err(MeshingError::InvalidOptions(
                "expected a positive strut radius and nonnegative finite blend".into(),
            ));
        }
        if segments.is_empty() || segments.len() > u32::MAX as usize {
            return Err(MeshingError::InvalidOptions(
                "expected a nonempty strut network".into(),
            ));
        }
        let mut boxes = Vec::with_capacity(segments.len());
        for &[a, b] in &segments {
            let d = sub(b, a);
            let d2 = dot(d, d);
            if !d2.is_finite() || d2 == 0. {
                return Err(MeshingError::InvalidOptions(
                    "strut endpoints must be finite and distinct".into(),
                ));
            }
            boxes.push([
                std::array::from_fn(|k| a[k].min(b[k])),
                std::array::from_fn(|k| a[k].max(b[k])),
            ]);
        }
        Ok(Self {
            segments,
            tree: Tree::new(&boxes),
            radius,
            radii,
            blend,
            reach2,
        })
    }

    /// The axis of a capsule has no unique normal. Use zero there, and
    /// retain the first closest normal at a hard minimum tie.
    pub fn sample(&self, p: Point) -> (f64, Point) {
        if !p.iter().all(|x| x.is_finite()) {
            return (f64::NAN, [f64::NAN; 3]);
        }
        let mut nearest = self.radius.max(self.blend);
        let mut normal = [0.; 3];
        let mut contributors = 0_u32;
        let mut sum = 0.;
        let mut weighted = [0.; 3];
        self.tree.visit_near(p, self.reach2, |i| {
            let [ra, rb] = self.radii[i];
            let [a, b] = self.segments[i];
            let (center, radius) = if ra == rb {
                (closest_on_segment(p, [a, b]), ra)
            } else {
                // Minimise |p-a-t d| - ra - t dr. When |dr| >= |d|,
                // the larger endpoint ball contains the whole sweep.
                let d = sub(b, a);
                let l2 = dot(d, d);
                let dr = rb - ra;
                let t = if dr * dr >= l2 {
                    if dr > 0. { 1. } else { 0. }
                } else {
                    let v = sub(p, a);
                    let axis = dot(v, d) / l2;
                    let perp = sub(v, d.map(|x| axis * x));
                    (axis + dr * (dot(perp, perp) / l2 / (l2 - dr * dr)).sqrt()).clamp(0., 1.)
                };
                (crate::lerp(a, b, t), ra + t * dr)
            };
            let v = sub(p, center);
            let d2 = dot(v, v);
            if d2 >= self.reach2 {
                return;
            }
            let length = d2.sqrt();
            let d = length - radius;
            let unit = if length > 0. {
                v.map(|x| x / length)
            } else {
                [0.; 3]
            };
            if d < nearest {
                nearest = d;
                normal = unit;
            }
            if self.blend > 0. && d < self.blend {
                contributors += 1;
                let w = self.blend - d;
                sum += w * w;
                for k in 0..3 {
                    weighted[k] += w * unit[k];
                }
            }
        });
        // A single contribution is exactly the capsule. Subtracting the
        // blend twice can lose the entire radius at large width ratios.
        if contributors > 1 && sum > 0. {
            let root = sum.sqrt();
            (self.blend - root, weighted.map(|x| x / root))
        } else {
            (nearest, normal)
        }
    }
}

impl ScalarField for StrutField {
    fn lipschitz_bound(&self) -> Option<f64> {
        // A minimum of capsule distances is 1-Lipschitz. The blend takes
        // the Euclidean norm of at most N such clamped distances.
        Some(if self.blend == 0. {
            1.
        } else {
            (self.segments.len() as f64).sqrt()
        })
    }

    fn value(&self, p: Point) -> f64 {
        self.sample(p).0
    }
    fn gradient(&self, p: Point) -> Option<Point> {
        Some(self.sample(p).1)
    }
    fn value_and_gradient(&self, p: Point) -> (f64, Option<Point>) {
        let (value, gradient) = self.sample(p);
        (value, Some(gradient))
    }
}
