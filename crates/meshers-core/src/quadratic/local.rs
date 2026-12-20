//! Local coordinates for evaluating a Tet10, never for moving its nodes.
use super::{Point, jacobian};

pub(super) struct Local {
    pub(super) nodes: [Point; 10],
    volume_exponent: i32,
}

impl Local {
    /// Translate to node zero, then scale each nonconstant axis into [-1, 1].
    /// Binary powers preserve signs and ratios without forming a scale product.
    pub(super) fn new(points: &[Point; 10]) -> Option<Self> {
        let mut nodes = points.map(|p| crate::sub(p, points[0]));
        let mut volume_exponent = 0;
        for axis in 0..3 {
            let extent = |x: &[Point; 10]| x.iter().map(|p| p[axis].abs()).fold(0., f64::max);
            let mut size = extent(&nodes);
            if size == 0. {
                continue;
            }
            if size >= f64::MIN_POSITIVE.recip() {
                // Even a finite pair can overflow on subtraction. Scale first,
                // leaving room for the difference and its reciprocal power.
                for (p, original) in nodes.iter_mut().zip(points) {
                    p[axis] = 0.125 * original[axis] - 0.125 * points[0][axis];
                }
                size = extent(&nodes);
                volume_exponent += 3;
            } else if size.is_subnormal() {
                for p in &mut nodes {
                    p[axis] /= f64::MIN_POSITIVE;
                }
                size /= f64::MIN_POSITIVE;
                volume_exponent -= 1022;
            }
            // For a normal binary64 value this is floor(log2(size)) + 1.
            let exponent = i32::try_from(size.to_bits() >> 52).ok()? - 1022;
            let factor = 2_f64.powi(-exponent);
            for p in &mut nodes {
                p[axis] *= factor;
            }
            volume_exponent += exponent;
        }
        nodes
            .iter()
            .flatten()
            .all(|v| v.is_finite())
            .then_some(Self {
                nodes,
                volume_exponent,
            })
    }

    pub(super) fn sampled_ratio(&self, probes: &[[f64; 4]]) -> f64 {
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for &l in probes {
            let d = jacobian(&self.nodes, l);
            low = low.min(d);
            high = high.max(d);
        }
        if high > 0. {
            low / high
        } else {
            f64::NEG_INFINITY
        }
    }

    pub(super) fn physical_volume(&self, mut volume: f64) -> f64 {
        // Apply the combined exponent in representable factors, even when
        // the determinant and the scale would overflow in opposite directions.
        let mut remaining = self.volume_exponent;
        while remaining != 0 {
            let step = remaining.clamp(-1022, 1022);
            volume *= 2_f64.powi(step);
            remaining -= step;
        }
        volume
    }
}
