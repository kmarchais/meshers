//! Periodic scalar fields evaluated entirely on the CPU.
use crate::{Point, implicit::ScalarField};

/// One term is `[kx, ky, kz, phase, amplitude]` in radians and field units.
pub type Mode = [f64; 5];
/// Sum of weighted sines with a phase and wave vector per term.
#[derive(Clone)]
pub struct Fourier(Vec<Mode>);
impl Fourier {
    /// Coefficients in evaluation order.
    pub fn modes(&self) -> &[Mode] {
        &self.0
    }

    /// Rejects empty or nonfinite coefficient tables.
    pub fn new(modes: Vec<Mode>) -> Result<Self, String> {
        if modes.is_empty()
            || modes.len() > i32::MAX as usize / 5
            || !modes.iter().flatten().all(|v| v.is_finite())
        {
            return Err("invalid Fourier mode table".into());
        }
        Ok(Self(modes))
    }
}
impl ScalarField for Fourier {
    fn value(&self, [x, y, z]: Point) -> f64 {
        self.0
            .iter()
            .map(|&[a, b, c, p, w]| w * (a * x + b * y + c * z + p).sin())
            .sum()
    }
    fn gradient(&self, [x, y, z]: Point) -> Option<Point> {
        let mut g = [0.; 3];
        for &[a, b, c, p, w] in &self.0 {
            let d = w * (a * x + b * y + c * z + p).cos();
            for (v, k) in g.iter_mut().zip([a, b, c]) {
                *v += k * d;
            }
        }
        Some(g)
    }
}
