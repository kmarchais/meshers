//! Periodic scalar fields evaluated entirely on the CPU.
use crate::{Point, implicit::ScalarField};

/// One term is `[kx, ky, kz, phase, amplitude]` in radians and field units.
pub type Mode = [f64; 5];

const MAX_FACTORED_AXIS_FREQS: usize = 32;
const MAX_FACTORED_TABLE: usize = 1 + 2 * MAX_FACTORED_AXIS_FREQS;

#[derive(Clone, Copy)]
enum AxisStep {
    /// Evaluate `(freq * coord).sin_cos()` directly.
    SinCos(f64),
    /// Exact double `2 * freqs[idx]` via double-angle identity (no trig call).
    Double(u8),
    /// Exact sum `freqs[a] + freqs[b]` via angle-addition identity (no trig call).
    Sum(u8, u8),
}

#[derive(Clone, Copy)]
struct FactoredMode {
    ix: u8,
    iy: u8,
    iz: u8,
    wc: f64,
    ws: f64,
    kx: f64,
    ky: f64,
    kz: f64,
}

#[derive(Clone)]
struct Factored {
    steps_x: Vec<AxisStep>,
    steps_y: Vec<AxisStep>,
    steps_z: Vec<AxisStep>,
    max_axis_freqs: usize,
    max_frequency: Point,
    modes: Vec<FactoredMode>,
}

impl Factored {
    fn build_axis_steps(freqs: &[f64]) -> Vec<AxisStep> {
        let mut steps = Vec::with_capacity(freqs.len());
        let mut depth: Vec<u8> = Vec::with_capacity(freqs.len());
        for (i, &f) in freqs.iter().enumerate() {
            let mut found = None;
            for j in 0..i {
                if depth[j] < 3 && f == 2. * freqs[j] {
                    found = Some((AxisStep::Double(j as u8), depth[j] + 1));
                    break;
                }
            }
            if found.is_none() {
                'pairs: for a in 0..i {
                    for b in a + 1..i {
                        let d = depth[a].max(depth[b]) + 1;
                        // Subtract the larger term to reject rounded sums.
                        if d <= 3 && f == freqs[a] + freqs[b] && f - freqs[b] == freqs[a] {
                            found = Some((AxisStep::Sum(a as u8, b as u8), d));
                            break 'pairs;
                        }
                    }
                }
            }
            match found {
                Some((step, d)) => {
                    steps.push(step);
                    depth.push(d);
                }
                None => {
                    steps.push(AxisStep::SinCos(f));
                    depth.push(0);
                }
            }
        }
        steps
    }

    // Keep phase roundoff small when splitting the argument across axes.
    // Above this scale use the original order of operations and range reduction.
    const MAX_ARGUMENT: f64 = 4096.;

    fn supports(&self, p: Point) -> bool {
        (0..3).all(|a| self.max_frequency[a] * p[a].abs() <= Self::MAX_ARGUMENT)
    }

    fn try_build(modes: &[Mode]) -> Option<Self> {
        let mut freqs_x = Vec::new();
        let mut freqs_y = Vec::new();
        let mut freqs_z = Vec::new();
        let collect = |freqs: &mut Vec<f64>, k: f64| -> Option<()> {
            if k == 0. {
                return Some(());
            }
            let mag = k.abs();
            if freqs.iter().any(|&f| f.to_bits() == mag.to_bits()) {
                return Some(());
            }
            if freqs.len() >= MAX_FACTORED_AXIS_FREQS {
                return None;
            }
            freqs.push(mag);
            Some(())
        };
        for &[kx, ky, kz, phase, _] in modes {
            if phase.abs() > Self::MAX_ARGUMENT {
                return None;
            }
            collect(&mut freqs_x, kx)?;
            collect(&mut freqs_y, ky)?;
            collect(&mut freqs_z, kz)?;
        }
        // Only factor when shared axis frequencies strictly reduce trig evaluations.
        if freqs_x.len() + freqs_y.len() + freqs_z.len() >= modes.len() {
            return None;
        }
        // Sort ascending so harmonic multiples (2w, 3w, ...) always follow their base.
        freqs_x.sort_by(f64::total_cmp);
        freqs_y.sort_by(f64::total_cmp);
        freqs_z.sort_by(f64::total_cmp);
        let slot = |freqs: &[f64], k: f64| -> u8 {
            if k == 0. {
                return 0;
            }
            let mag = k.abs();
            let pos = freqs
                .iter()
                .position(|&f| f.to_bits() == mag.to_bits())
                .unwrap();
            if k < 0. {
                (freqs.len() + 1 + pos) as u8
            } else {
                (1 + pos) as u8
            }
        };
        let factored_modes = modes
            .iter()
            .map(|&[kx, ky, kz, p, w]| {
                let (sp, cp) = p.sin_cos();
                FactoredMode {
                    ix: slot(&freqs_x, kx),
                    iy: slot(&freqs_y, ky),
                    iz: slot(&freqs_z, kz),
                    wc: w * cp,
                    ws: w * sp,
                    kx,
                    ky,
                    kz,
                }
            })
            .collect();
        let max_axis_freqs = freqs_x.len().max(freqs_y.len()).max(freqs_z.len());
        Some(Self {
            steps_x: Self::build_axis_steps(&freqs_x),
            steps_y: Self::build_axis_steps(&freqs_y),
            steps_z: Self::build_axis_steps(&freqs_z),
            max_axis_freqs,
            max_frequency: [&freqs_x, &freqs_y, &freqs_z].map(|v| v.last().copied().unwrap_or(0.)),
            modes: factored_modes,
        })
    }

    #[inline]
    fn fill_axis<const N: usize>(steps: &[AxisStep], coord: f64, table: &mut [(f64, f64); N]) {
        table[0] = (0., 1.);
        let u = steps.len();
        for (i, &step) in steps.iter().enumerate() {
            let (s, c) = match step {
                AxisStep::SinCos(k) => (k * coord).sin_cos(),
                AxisStep::Double(j) => {
                    let (s0, c0) = table[1 + usize::from(j)];
                    (2. * s0 * c0, c0 * c0 - s0 * s0)
                }
                AxisStep::Sum(a, b) => {
                    let (sa, ca) = table[1 + usize::from(a)];
                    let (sb, cb) = table[1 + usize::from(b)];
                    (sa * cb + ca * sb, ca * cb - sa * sb)
                }
            };
            table[1 + i] = (s, c);
            table[1 + u + i] = (-s, c);
        }
    }

    #[inline]
    fn value_with_cap<const N: usize>(&self, [x, y, z]: Point) -> f64 {
        let mut sc_x = [(0., 1.); N];
        let mut sc_y = [(0., 1.); N];
        let mut sc_z = [(0., 1.); N];
        Self::fill_axis(&self.steps_x, x, &mut sc_x);
        Self::fill_axis(&self.steps_y, y, &mut sc_y);
        Self::fill_axis(&self.steps_z, z, &mut sc_z);
        let mut val = 0.;
        for m in &self.modes {
            let (sx, cx) = sc_x[usize::from(m.ix)];
            let (sy, cy) = sc_y[usize::from(m.iy)];
            let (sz, cz) = sc_z[usize::from(m.iz)];
            let sxy = sx * cy + cx * sy;
            let cxy = cx * cy - sx * sy;
            let s = sxy * cz + cxy * sz;
            let c = cxy * cz - sxy * sz;
            val += m.wc * s + m.ws * c;
        }
        val
    }

    #[inline]
    fn gradient_with_cap<const N: usize>(&self, [x, y, z]: Point) -> Point {
        let mut sc_x = [(0., 1.); N];
        let mut sc_y = [(0., 1.); N];
        let mut sc_z = [(0., 1.); N];
        Self::fill_axis(&self.steps_x, x, &mut sc_x);
        Self::fill_axis(&self.steps_y, y, &mut sc_y);
        Self::fill_axis(&self.steps_z, z, &mut sc_z);
        let mut gx = 0.;
        let mut gy = 0.;
        let mut gz = 0.;
        for m in &self.modes {
            let (sx, cx) = sc_x[usize::from(m.ix)];
            let (sy, cy) = sc_y[usize::from(m.iy)];
            let (sz, cz) = sc_z[usize::from(m.iz)];
            let sxy = sx * cy + cx * sy;
            let cxy = cx * cy - sx * sy;
            let s = sxy * cz + cxy * sz;
            let c = cxy * cz - sxy * sz;
            let d = m.wc * c - m.ws * s;
            gx += m.kx * d;
            gy += m.ky * d;
            gz += m.kz * d;
        }
        [gx, gy, gz]
    }

    #[inline]
    fn value_and_gradient_with_cap<const N: usize>(&self, [x, y, z]: Point) -> (f64, Point) {
        let mut sc_x = [(0., 1.); N];
        let mut sc_y = [(0., 1.); N];
        let mut sc_z = [(0., 1.); N];
        Self::fill_axis(&self.steps_x, x, &mut sc_x);
        Self::fill_axis(&self.steps_y, y, &mut sc_y);
        Self::fill_axis(&self.steps_z, z, &mut sc_z);
        let mut val = 0.;
        let mut gx = 0.;
        let mut gy = 0.;
        let mut gz = 0.;
        for m in &self.modes {
            let (sx, cx) = sc_x[usize::from(m.ix)];
            let (sy, cy) = sc_y[usize::from(m.iy)];
            let (sz, cz) = sc_z[usize::from(m.iz)];
            let sxy = sx * cy + cx * sy;
            let cxy = cx * cy - sx * sy;
            let s = sxy * cz + cxy * sz;
            let c = cxy * cz - sxy * sz;
            val += m.wc * s + m.ws * c;
            let d = m.wc * c - m.ws * s;
            gx += m.kx * d;
            gy += m.ky * d;
            gz += m.kz * d;
        }
        (val, [gx, gy, gz])
    }

    #[inline]
    fn value(&self, p: Point) -> f64 {
        match self.max_axis_freqs {
            0..=1 => self.value_with_cap::<3>(p),
            2..=4 => self.value_with_cap::<9>(p),
            5..=8 => self.value_with_cap::<17>(p),
            _ => self.value_with_cap::<MAX_FACTORED_TABLE>(p),
        }
    }

    #[inline]
    fn gradient(&self, p: Point) -> Point {
        match self.max_axis_freqs {
            0..=1 => self.gradient_with_cap::<3>(p),
            2..=4 => self.gradient_with_cap::<9>(p),
            5..=8 => self.gradient_with_cap::<17>(p),
            _ => self.gradient_with_cap::<MAX_FACTORED_TABLE>(p),
        }
    }

    #[inline]
    fn value_and_gradient(&self, p: Point) -> (f64, Point) {
        match self.max_axis_freqs {
            0..=1 => self.value_and_gradient_with_cap::<3>(p),
            2..=4 => self.value_and_gradient_with_cap::<9>(p),
            5..=8 => self.value_and_gradient_with_cap::<17>(p),
            _ => self.value_and_gradient_with_cap::<MAX_FACTORED_TABLE>(p),
        }
    }
}

/// Sum of weighted sines with a phase and wave vector per term.
#[derive(Clone)]
pub struct Fourier {
    modes: Vec<Mode>,
    factored: Option<Factored>,
    lipschitz: Option<f64>,
}
impl Fourier {
    /// Coefficients in evaluation order.
    pub fn modes(&self) -> &[Mode] {
        &self.modes
    }

    /// Rejects empty or nonfinite coefficient tables.
    pub fn new(modes: Vec<Mode>) -> Result<Self, String> {
        if modes.is_empty()
            || modes.len() > i32::MAX as usize / 5
            || !modes.iter().flatten().all(|v| v.is_finite())
        {
            return Err("invalid Fourier mode table".into());
        }
        let factored = Factored::try_build(&modes);
        let lipschitz_sum: f64 = modes
            .iter()
            .map(|&[a, b, c, _, w]| w.abs() * (a * a + b * b + c * c).sqrt())
            .sum();
        let lipschitz = (lipschitz_sum * (1. + 1e-12))
            .is_finite()
            .then_some(lipschitz_sum * (1. + 1e-12));
        Ok(Self {
            modes,
            factored,
            lipschitz,
        })
    }

    fn value_direct(&self, [x, y, z]: Point) -> f64 {
        self.modes
            .iter()
            .map(|&[a, b, c, p, w]| w * (a * x + b * y + c * z + p).sin())
            .sum()
    }

    fn gradient_direct(&self, [x, y, z]: Point) -> Point {
        let mut g = [0.; 3];
        for &[a, b, c, p, w] in &self.modes {
            let d = w * (a * x + b * y + c * z + p).cos();
            g[0] += a * d;
            g[1] += b * d;
            g[2] += c * d;
        }
        g
    }

    fn value_and_gradient_direct(&self, [x, y, z]: Point) -> (f64, Point) {
        let mut val = 0.;
        let mut gx = 0.;
        let mut gy = 0.;
        let mut gz = 0.;
        for &[a, b, c, p, w] in &self.modes {
            let (s, cs) = (a * x + b * y + c * z + p).sin_cos();
            val += w * s;
            let d = w * cs;
            gx += a * d;
            gy += b * d;
            gz += c * d;
        }
        (val, [gx, gy, gz])
    }
}
impl ScalarField for Fourier {
    fn lipschitz_bound(&self) -> Option<f64> {
        self.lipschitz
    }
    fn edge_deviation_bound(&self, [dx, dy, dz]: Point) -> Option<f64> {
        let mut sum = 0.;
        for &[a, b, c, _, w] in &self.modes {
            let kd = a * dx + b * dy + c * dz;
            sum += w.abs() * kd * kd;
        }
        let bound = 0.125 * sum * (1. + 1e-12);
        bound.is_finite().then_some(bound)
    }
    fn value(&self, p: Point) -> f64 {
        if let Some(factored) = &self.factored
            && factored.supports(p)
        {
            return factored.value(p);
        }
        self.value_direct(p)
    }
    fn gradient(&self, p: Point) -> Option<Point> {
        if let Some(factored) = &self.factored
            && factored.supports(p)
        {
            return Some(factored.gradient(p));
        }
        Some(self.gradient_direct(p))
    }
    fn value_and_gradient(&self, p: Point) -> (f64, Option<Point>) {
        if let Some(factored) = &self.factored
            && factored.supports(p)
        {
            let (v, g) = factored.value_and_gradient(p);
            return (v, Some(g));
        }
        let (v, g) = self.value_and_gradient_direct(p);
        (v, Some(g))
    }
    fn values_and_gradients(&self, points: &[Point]) -> (Vec<f64>, Vec<Option<Point>>) {
        let mut vals = Vec::with_capacity(points.len());
        let mut grads = Vec::with_capacity(points.len());
        for &p in points {
            let (v, g) = self.value_and_gradient(p);
            vals.push(v);
            grads.push(g);
        }
        (vals, grads)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

    #[test]
    fn near_harmonics_preserve_field_sign_and_gradient() {
        let steps = Factored::build_axis_steps(&[1., 2., 2. + 1e-13, 3. + 1e-13]);
        assert!(matches!(steps[1], AxisStep::Double(_)));
        assert!(matches!(steps[2], AxisStep::SinCos(_)));
        assert!(matches!(
            Factored::build_axis_steps(&[1., 2., 3. + 1e-13])[2],
            AxisStep::SinCos(_)
        ));
        for k in [2e13 + 1., 3e13 + 1.] {
            let field = Fourier::new(vec![
                [1e13, 0., 0., 0., 1.],
                [1e13, 0., 0., 0., -1.],
                [2e13, 0., 0., 0., 0.],
                [k, 0., 0., 0., 1.],
            ])
            .unwrap();
            let p = [1., 0., 0.];
            let (value, gradient) = field.value_and_gradient_direct(p);
            assert_eq!(field.value(p), value);
            assert_eq!(field.gradient(p), Some(gradient));
            assert_eq!(field.value_and_gradient(p), (value, Some(gradient)));
        }
    }

    #[test]
    fn factored_evaluation_matches_direct_sum() {
        let mut modes = vec![];
        for i in 0..3 {
            for sign in [1., -1.] {
                let mut m = [0., 0., 0., 0., 0.5];
                m[i] = TAU;
                m[(i + 1) % 3] = sign * TAU;
                modes.push(m);
            }
        }
        let mut seed = 451_u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as f64 / u32::MAX as f64
        };
        for _ in 6..96 {
            let mut m = [0.; 5];
            for v in &mut m[..3] {
                *v = ((7. * next()).floor() - 3.) * TAU;
            }
            m[3] = TAU * next();
            m[4] = 0.04 / 96_f64.sqrt();
            modes.push(m);
        }
        let f = Fourier::new(modes).unwrap();
        assert!(f.factored.is_some());
        for k in 0..256 {
            let p = [
                (k as f64 * 0.137).fract(),
                (k as f64 * 0.293).fract(),
                (k as f64 * 0.419).fract(),
            ];
            let v_ref = f.value_direct(p);
            let g_ref = f.gradient_direct(p);
            let v = f.value(p);
            let g = f.gradient(p).unwrap();
            let (vg_v, vg_g) = f.value_and_gradient(p);
            let vg_g = vg_g.unwrap();
            assert!((v - v_ref).abs() < 1e-13, "{v} vs {v_ref}");
            assert!((vg_v - v_ref).abs() < 1e-13, "{vg_v} vs {v_ref}");
            for a in 0..3 {
                assert!((g[a] - g_ref[a]).abs() < 1e-12, "{g:?} vs {g_ref:?}");
                assert!((vg_g[a] - g_ref[a]).abs() < 1e-12, "{vg_g:?} vs {g_ref:?}");
            }
        }
    }
}
