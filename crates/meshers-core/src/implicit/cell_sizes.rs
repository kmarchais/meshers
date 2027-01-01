//! Piecewise constant sizes on the original Tet4 cells, independent of later edits.
use super::ScalarField;
use crate::{MeshingError, Point};
use robust::{Coord3D, orient3d};

type Sample = ([Point; 4], f64);

/// Spatial snapshot of target lengths on a set of positively oriented tetrahedra.
/// A point shared by several cells takes the smallest incident target. Points
/// outside all supplied cells take the caller's explicit exterior length.
pub struct CellSizeField {
    samples: Vec<Sample>,
    root: Node,
    outside: f64,
}

fn coord([x, y, z]: Point) -> Coord3D<f64> {
    Coord3D { x, y, z }
}

impl CellSizeField {
    /// Build a bounding box tree from pairs of Tet4 corner coordinates and lengths.
    ///
    /// # Errors
    /// Rejects empty input, invalid or inverted cells and nonpositive or nonfinite sizes.
    pub fn new(mut samples: Vec<([Point; 4], f64)>, outside: f64) -> Result<Self, MeshingError> {
        let invalid = |message: &str| MeshingError::InvalidOptions(message.into());
        if samples.is_empty() {
            return Err(invalid("size_field requires a nonempty cell selection"));
        }
        if !outside.is_finite()
            || outside <= 0.
            || samples.iter().any(|(_, h)| !h.is_finite() || *h <= 0.)
        {
            return Err(invalid("size_field must contain finite positive lengths"));
        }
        for (vertices, _) in &samples {
            if vertices.iter().flatten().any(|x| !x.is_finite()) {
                return Err(invalid("nonfinite cell coordinates"));
            }
            // orient3d has the opposite sign to the Meshers determinant.
            let [a, b, c, d] = vertices.map(coord);
            let orientation = orient3d(a, b, c, d);
            if !orientation.is_finite() || orientation >= 0. {
                return Err(invalid("size_field requires positive Tet4 volumes"));
            }
        }
        let root = Node::build(&mut samples);
        Ok(Self {
            samples,
            root,
            outside,
        })
    }
}

impl ScalarField for CellSizeField {
    fn value(&self, point: Point) -> f64 {
        self.root
            .sample(&self.samples, point)
            .unwrap_or(self.outside)
    }
}

struct Node {
    lo: Point,
    hi: Point,
    children: Option<Box<[Node; 2]>>,
}

impl Node {
    fn build(samples: &mut [Sample]) -> Self {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (vertices, _) in samples.iter() {
            for p in vertices {
                for i in 0..3 {
                    lo[i] = lo[i].min(p[i]);
                    hi[i] = hi[i].max(p[i]);
                }
            }
        }
        // Both children use contiguous halves of the same sample array. Median
        // partition keeps the depth bounded even when all centroids coincide.
        let children = (samples.len() > 8).then(|| {
            let axis = (0..3)
                .max_by(|&a, &b| (hi[a] - lo[a]).total_cmp(&(hi[b] - lo[b])))
                .unwrap();
            let center = |s: &Sample| s.0.iter().map(|p| p[axis] * 0.25).sum::<f64>();
            let mid = samples.len() / 2;
            samples.select_nth_unstable_by(mid, |a, b| center(a).total_cmp(&center(b)));
            let (left, right) = samples.split_at_mut(mid);
            Box::new([Self::build(left), Self::build(right)])
        });
        Self { lo, hi, children }
    }

    fn sample(&self, samples: &[Sample], point: Point) -> Option<f64> {
        if (0..3).any(|i| point[i] < self.lo[i] || point[i] > self.hi[i]) {
            return None;
        }
        if let Some(children) = &self.children {
            let (left, right) = samples.split_at(samples.len() / 2);
            return children[0]
                .sample(left, point)
                .into_iter()
                .chain(children[1].sample(right, point))
                .reduce(f64::min);
        }
        let p = coord(point);
        samples
            .iter()
            .filter_map(|(vertices, h)| {
                let [a, b, c, d] = vertices.map(coord);
                (orient3d(p, b, c, d) <= 0.
                    && orient3d(a, p, c, d) <= 0.
                    && orient3d(a, b, p, d) <= 0.
                    && orient3d(a, b, c, p) <= 0.)
                    .then_some(*h)
            })
            .reduce(f64::min)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adjacent_cells_in_different_branches_use_the_smaller_target() {
        let samples = (0..20)
            .rev()
            .map(|i| {
                let x = f64::from(i);
                let vertices = [[x, 0., 0.], [x + 1., 0., 0.], [x, 1., 0.], [x, 0., 1.]];
                (vertices, x + 1.)
            })
            .collect();
        let field = CellSizeField::new(samples, 0.5).unwrap();
        // The common vertex lies on the split plane. The exterior value
        // must never compete with the targets of cells that contain it.
        assert_eq!(field.value([10., 0., 0.]), 10.);
        for i in 0..20 {
            let x = f64::from(i);
            assert_eq!(field.value([x + 0.25, 0.25, 0.25]), x + 1.);
            assert_eq!(field.value([x + 0.75, 0.75, 0.]), 0.5);
        }
    }
}
