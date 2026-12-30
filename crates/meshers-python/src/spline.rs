//! Tensor product cubic B-splines with one period per unit interval.
use meshers_core::{
    Mesh, Point,
    accelerator::{Group, WallFactory, WallSearch},
};
use numpy::{
    AllowTypeChange, IntoPyArray, PyArray1, PyArrayLike2, PyArrayLike3, PyReadonlyArray1,
    PyReadonlyArray2,
};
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
// a Python call. Only prepare_vertices opts into device acceptance.
struct Search {
    engine: Py<PyAny>,
    checked: bool,
    interior_fraction: f64,
}

impl Spline {
    // Older factories implement only the per-color callback. Optional bulk
    // methods own all their arrays and must report device errors to Python.
    fn stage<T>(
        &self,
        name: &str,
        run: impl FnOnce(Python<'_>, &Bound<'_, PyAny>) -> PyResult<T>,
    ) -> Result<Option<T>, String> {
        Python::attach(|py| {
            let Some(factory) = self.search.as_ref() else {
                return Ok(None);
            };
            let factory = factory.bind(py);
            if !factory.hasattr(name)? {
                return Ok(None);
            }
            if self.padded.len() > i32::MAX as usize {
                return Err(PyValueError::new_err("spline indices must fit in int32"));
            }
            run(py, &factory.getattr(name)?).map(Some)
        })
        .map_err(|e: PyErr| e.to_string())
    }
}

impl WallFactory for Spline {
    fn gaps_clear(
        &self,
        scale: f64,
        points: &[Point],
        cells: [usize; 3],
        samples: usize,
        depth: f64,
    ) -> Result<bool, String> {
        self.stage("gaps_clear", |py, func| {
            func.call1((
                self.padded.clone().into_pyarray(py),
                (self.size, scale),
                points.as_flattened().to_vec().into_pyarray(py),
                cells,
                (samples, depth),
            ))?
            .extract()
        })
        .map(Option::unwrap_or_default)
    }

    fn crossings(&self, scale: f64, rows: &[[f64; 8]]) -> Result<Option<Vec<Point>>, String> {
        self.stage("crossings", |py, func| {
            let result = func.call1((
                self.padded.clone().into_pyarray(py),
                self.size,
                scale,
                rows.as_flattened().to_vec().into_pyarray(py),
            ))?;
            let data = result.extract::<PyReadonlyArray2<'_, f64>>()?;
            if data.as_array().shape() != [rows.len(), 3] {
                return Err(PyValueError::new_err("invalid crossing shape"));
            }
            Ok(data
                .as_array()
                .outer_iter()
                .map(|p| [p[0], p[1], p[2]])
                .collect())
        })
    }

    fn face_mates(&self, tets: &[meshers_core::Tet]) -> Result<Option<Vec<i32>>, String> {
        self.stage("face_mates", |py, func| {
            // The caller limits point indices to 21 bits.
            let cells: Vec<_> = tets.as_flattened().iter().map(|&v| v as i32).collect();
            let result = func.call1((cells.into_pyarray(py),))?;
            let data = result.extract::<PyReadonlyArray1<'_, i32>>()?;
            Ok(data.as_slice()?.to_vec())
        })
    }

    fn resolved(
        &self,
        scale: f64,
        mesh: &Mesh,
        tolerance: f64,
        cosine: f64,
    ) -> Result<bool, String> {
        if mesh.surface.is_empty() || mesh.surface.len() > i32::MAX as usize {
            return Ok(false);
        }
        self.stage("resolved", |py, func| {
            let faces: Vec<_> = mesh
                .surface
                .as_flattened()
                .iter()
                .map(|&v| i32::try_from(v))
                .collect::<Result<_, _>>()?;
            func.call1((
                self.padded.clone().into_pyarray(py),
                self.size,
                scale,
                mesh.points.as_flattened().to_vec().into_pyarray(py),
                faces.into_pyarray(py),
                tolerance,
                cosine,
            ))?
            .extract()
        })
        .map(Option::unwrap_or_default)
    }

    fn coverage(&self, scale: f64, grid: [usize; 3]) -> Result<Option<Vec<f32>>, String> {
        self.stage("coverage", |py, func| {
            let result =
                func.call1((self.padded.clone().into_pyarray(py), self.size, scale, grid))?;
            let data = result.extract::<PyReadonlyArray1<'_, f32>>()?;
            Ok(data.as_slice()?.to_vec())
        })
    }

    fn prepare_vertices(
        &self,
        mesh: &Mesh,
        groups: &[Group],
        scale: f64,
        tolerance: f64,
        guard_orientation: bool,
    ) -> Result<Box<dyn WallSearch>, String> {
        let limit = i32::MAX as usize;
        if mesh.tets.len() > limit / 4
            || mesh.points.len() > limit / 5
            || mesh.surface.len() > limit / 3
        {
            return self.prepare(mesh, groups, scale);
        }
        let search = self.stage("prepare_vertices", |py, func| {
            // Keep each tet once. The CSR entries follow the CPU summation order.
            let mut records = Vec::with_capacity(groups.len() * 5);
            let mut incidence = Vec::with_capacity(4 * mesh.tets.len());
            let mut faces = Vec::new();
            for (members, incident, boundary) in groups {
                let start = incidence.len() as i32;
                let surface = (faces.len() / 3) as i32;
                if members.len() == 1 {
                    incidence.extend(incident.iter().map(|&i| i as i32));
                    faces.extend(boundary.as_flattened().iter().map(|&i| i as i32));
                }
                records.extend([
                    members[0] as i32,
                    start,
                    incidence.len() as i32,
                    surface,
                    (faces.len() / 3) as i32,
                ]);
            }
            let cells: Vec<_> = mesh.tets.as_flattened().iter().map(|&i| i as i32).collect();
            let engine = func.call1((
                self.padded.clone().into_pyarray(py),
                self.size,
                scale,
                (
                    records.into_pyarray(py),
                    cells.into_pyarray(py),
                    faces.into_pyarray(py),
                    incidence.into_pyarray(py),
                ),
                (tolerance, guard_orientation),
            ))?;
            let interior_fraction = engine.getattr("interior_fraction")?.extract::<f64>()?;
            if !(0.0..=1.0).contains(&interior_fraction) {
                return Err(PyValueError::new_err("invalid interior vertex fraction"));
            }
            Ok(Box::new(Search {
                engine: engine.unbind(),
                checked: true,
                interior_fraction,
            }) as Box<dyn WallSearch>)
        })?;
        match search {
            Some(search) => Ok(search),
            None => self.prepare(mesh, groups, scale),
        }
    }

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
            Ok(Box::new(Search {
                engine,
                checked: false,
                interior_fraction: 0.,
            }) as Box<dyn WallSearch>)
        })
    }
}

impl WallSearch for Search {
    fn device_acceptance(&self) -> bool {
        self.checked
    }

    fn interior_fraction(&self) -> f64 {
        self.interior_fraction
    }

    fn candidates(
        &mut self,
        points: &[Point],
        groups: &[usize],
        h: f64,
        weight: f64,
        pass: usize,
    ) -> Result<Vec<Point>, String> {
        Python::attach(|py| -> PyResult<_> {
            let result = self.engine.call1(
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
