//! Tensor product cubic B-splines with one period per unit interval.
use meshers_core::Point;
use numpy::{AllowTypeChange, IntoPyArray, PyArray1, PyArrayLike2, PyArrayLike3};
use pyo3::{exceptions::PyValueError, prelude::*};
use std::sync::Arc;

/// Coefficients on a cubic lattice, excluding repeated endpoints.
#[pyclass(frozen, skip_from_py_object)]
pub(super) struct PeriodicSplineField(pub Arc<Spline>);

pub(super) struct Spline {
    size: usize,
    padded: Vec<f64>,
}

#[pymethods]
impl PeriodicSplineField {
    #[new]
    fn new(coefficients: PyArrayLike3<'_, f64, AllowTypeChange>) -> PyResult<Self> {
        let grid = coefficients.as_array();
        let size = grid.shape()[0];
        if size == 0 || grid.shape() != [size; 3] || !grid.iter().all(|v| v.is_finite()) {
            return Err(PyValueError::new_err(
                "expected a nonempty cubic array of finite coefficients",
            ));
        }
        // Each cell reads its four consecutive knots at offsets -1, 0, 1, 2.
        let stride = size + 3;
        let mut padded = Vec::with_capacity(stride.pow(3));
        let knots = (0..stride)
            .map(|i| (i + size - 1) % size)
            .collect::<Vec<_>>();
        for &i in &knots {
            for &j in &knots {
                for &k in &knots {
                    padded.push(grid[[i, j, k]]);
                }
            }
        }
        Ok(Self(Arc::new(Spline { size, padded })))
    }

    fn values<'py>(
        &self,
        py: Python<'py>,
        points: PyArrayLike2<'py, f64, AllowTypeChange>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let points = points.as_array();
        if points.ncols() != 3 {
            return Err(PyValueError::new_err("expected points of shape (N, 3)"));
        }
        Ok(points
            .outer_iter()
            .map(|p| self.0.sample::<false>([p[0], p[1], p[2]]).0)
            .collect::<Vec<_>>()
            .into_pyarray(py))
    }

    fn gradient(&self, x: f64, y: f64, z: f64) -> Point {
        self.0.sample::<true>([x, y, z]).1
    }
}

fn basis(p: f64, n: f64) -> (usize, [f64; 4], [f64; 4]) {
    let mut x = p * n;
    if !(0.0..n).contains(&x) {
        x -= (x / n).floor() * n;
        if !(0.0..n).contains(&x) {
            x = 0.0;
        }
    }
    let knot = x as usize;
    let t = x - knot as f64;
    let z = 1.0 - t;
    let a = z * z * z / 6.0;
    let b = (t * t * (t - 2.0) * 3.0 + 4.0) / 6.0;
    let c = (z * z * (z - 2.0) * 3.0 + 4.0) / 6.0;
    let quadratic = 1.5 * (t * t);
    (
        knot,
        [a, b, c, 1.0 - a - b - c],
        [
            -0.5 * z * z,
            -2.0 * t + quadratic,
            0.5 + t - quadratic,
            0.5 * (t * t),
        ],
    )
}

fn dot(line: &[f64], w: [f64; 4]) -> f64 {
    line[0] * w[0] + line[1] * w[1] + line[2] * w[2] + line[3] * w[3]
}

impl Spline {
    /// Contract z once per row. The same row values feed x and y derivatives.
    pub(super) fn sample<const GRAD: bool>(&self, p: Point) -> (f64, Point) {
        if !p.iter().all(|v| v.is_finite()) {
            return (f64::NAN, [f64::NAN; 3]);
        }
        let n = self.size as f64;
        let [(x, wx, dx), (y, wy, dy), (z, wz, dz)] = p.map(|v| basis(v, n));
        let stride = self.size + 3;
        let mut value = 0.0;
        let mut gradient = [0.0; 3];
        for i in 0..4 {
            let mut plane = 0.0;
            let mut plane_y = 0.0;
            let mut plane_z = 0.0;
            for j in 0..4 {
                let offset = ((x + i) * stride + y + j) * stride + z;
                let line = &self.padded[offset..offset + 4];
                let row = dot(line, wz);
                plane += wy[j] * row;
                if GRAD {
                    plane_y += dy[j] * row;
                    plane_z += wy[j] * dot(line, dz);
                }
            }
            value += wx[i] * plane;
            if GRAD {
                gradient[0] += dx[i] * plane;
                gradient[1] += wx[i] * plane_y;
                gradient[2] += wx[i] * plane_z;
            }
        }
        (value, gradient.map(|v| v * n))
    }
}
