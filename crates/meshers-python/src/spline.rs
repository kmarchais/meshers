//! Tensor product cubic B-splines with one period per unit interval.
use meshers_core::{
    Mesh, Point,
    accelerator::{Group, WallFactory, WallSearch},
};
use numpy::{AllowTypeChange, IntoPyArray, PyArray1, PyArrayLike2, PyArrayLike3, PyReadonlyArray2};
use pyo3::{exceptions::PyValueError, prelude::*};
use std::sync::Arc;

/// Coefficients on a cubic lattice, excluding repeated endpoints.
#[pyclass(frozen, skip_from_py_object)]
pub(super) struct PeriodicSplineField(pub Arc<Spline>);

pub(super) struct Spline {
    size: usize,
    padded: Vec<f64>,
    pub(super) search: Option<Py<PyAny>>,
}

#[pymethods]
impl PeriodicSplineField {
    #[new]
    #[pyo3(signature = (coefficients, *, wall_search=None))]
    fn new(
        coefficients: PyArrayLike3<'_, f64, AllowTypeChange>,
        wall_search: Option<Py<PyAny>>,
    ) -> PyResult<Self> {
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
        Ok(Self(Arc::new(Spline {
            size,
            padded,
            search: wall_search,
        })))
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

// The callable owns its arrays. The worker never borrows Rust storage across
// a Python call and all positions are checked again by the mesher.
struct Search(Py<PyAny>);

impl WallFactory for Spline {
    fn prepare(
        &self,
        mesh: &Mesh,
        groups: &[Group],
        scale: f64,
    ) -> Result<Box<dyn WallSearch>, String> {
        let mut records = Vec::with_capacity(groups.len() * 5);
        let mut cells = Vec::new();
        let mut faces = Vec::new();
        for (members, incident, boundary) in groups {
            let start = cells.len() / 4;
            let surface = faces.len() / 3;
            if members.len() == 1 && !boundary.is_empty() {
                for &i in incident {
                    cells.extend(mesh.tets[i]);
                }
                faces.extend_from_slice(boundary.as_flattened());
            }
            records.extend([members[0], start, cells.len() / 4, surface, faces.len() / 3]);
        }
        let factory = self.search.as_ref().ok_or("missing wall search")?;
        Python::attach(|py| {
            let engine = factory
                .call1(
                    py,
                    (
                        self.padded.clone().into_pyarray(py),
                        self.size,
                        scale,
                        records.into_pyarray(py),
                        cells.into_pyarray(py),
                        faces.into_pyarray(py),
                    ),
                )
                .map_err(|e| e.to_string())?;
            Ok(Box::new(Search(engine)) as Box<dyn WallSearch>)
        })
    }
}

impl WallSearch for Search {
    fn candidates(
        &mut self,
        points: &[Point],
        groups: &[usize],
        h: f64,
        weight: f64,
        pass: usize,
    ) -> Result<Vec<Point>, String> {
        Python::attach(|py| -> PyResult<_> {
            let result = self.0.call1(
                py,
                (
                    points.as_flattened().to_vec().into_pyarray(py),
                    groups.to_vec().into_pyarray(py),
                    h,
                    weight,
                    pass,
                ),
            )?;
            let data = result.extract::<PyReadonlyArray2<'_, f64>>(py)?;
            let array = data.as_array();
            if array.shape() != [groups.len(), 3] {
                return Err(PyValueError::new_err(
                    "expected one 3D wall point per group",
                ));
            }
            Ok(array.outer_iter().map(|p| [p[0], p[1], p[2]]).collect())
        })
        .map_err(|e| e.to_string())
    }
}
