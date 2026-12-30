mod cad;
mod compiled;
mod fields;
mod intersection;
mod laguerre;
mod particles;
mod spline;
mod surface;
use meshers_core::{
    MeshingError, Point,
    implicit::{self, ScalarField},
};
use numpy::{IntoPyArray, PyReadonlyArray1, PyReadonlyArray2, ndarray::Array2};
use pyo3::{
    exceptions::{PyRuntimeError, PyTypeError, PyValueError},
    prelude::*,
    types::{PyDict, PyList},
};
use std::cell::Cell;
use std::f64::consts::TAU;
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicBool, AtomicUsize, Ordering},
};

pyo3::create_exception!(_meshers, MeshingFailure, PyRuntimeError);
pyo3::create_exception!(_meshers, CancelledError, PyRuntimeError);

#[pyclass(skip_from_py_object)]
#[derive(Clone, Default)]
struct CancellationToken {
    flag: Arc<AtomicBool>,
}
#[pymethods]
impl CancellationToken {
    #[new]
    fn new() -> Self {
        Self::default()
    }
    fn cancel(&self) {
        self.flag.store(true, Ordering::Relaxed);
    }
    #[getter]
    fn cancelled(&self) -> bool {
        self.flag.load(Ordering::Relaxed)
    }
}

enum Native {
    Builtin(String),
    Particles(Arc<meshers_core::fields::ParticleSet>),
    Spline(Arc<spline::Spline>),
    Struts(Arc<meshers_core::fields::StrutField>),
}

struct Field {
    compiled: Option<(compiled::Kernel, compiled::Kernel, bool)>,
    native: Option<Native>,
    callback: Option<Py<PyAny>>,
    derivative: Option<Py<PyAny>>,
    error: Mutex<Option<PyErr>>,
    failed: AtomicBool,
    cancellation: Arc<AtomicBool>,
    step: Point,
    calls: AtomicUsize,
    owner: std::thread::ThreadId,
    batch_size: usize,
}
thread_local! {
    static THREAD_ID: std::thread::ThreadId = std::thread::current().id();
    static SIGNAL_CHECKS: Cell<usize> = const { Cell::new(0) };
}
fn native_value(field: &Native, p: Point) -> f64 {
    let name = match field {
        Native::Builtin(name) => name.as_str(),
        Native::Struts(struts) => return struts.sample(p).0,
        Native::Spline(field) => return field.sample::<false>(p).0,
        Native::Particles(field) => return field.value(p),
    };
    let [x, y, z] = p.map(|v| TAU * v);
    match name {
        "gyroid" => x.sin() * y.cos() + y.sin() * z.cos() + z.sin() * x.cos(),
        "schwarz_p" => x.cos() + y.cos() + z.cos(),
        _ => {
            x.sin() * y.sin() * z.sin()
                + x.sin() * y.cos() * z.cos()
                + x.cos() * y.sin() * z.cos()
                + x.cos() * y.cos() * z.sin()
        }
    }
}
fn native_gradient(field: &Native, p: Point) -> Point {
    let name = match field {
        Native::Builtin(name) => name.as_str(),
        Native::Struts(struts) => return struts.sample(p).1,
        Native::Spline(field) => return field.sample::<true>(p).1,
        Native::Particles(field) => return field.gradient(p).unwrap_or_default(),
    };
    let [x, y, z] = p.map(|v| TAU * v);
    let [sx, sy, sz] = [x.sin(), y.sin(), z.sin()];
    let [cx, cy, cz] = [x.cos(), y.cos(), z.cos()];
    match name {
        "gyroid" => [cx * cy - sz * sx, cy * cz - sx * sy, cz * cx - sy * sz],
        "schwarz_p" => [-sx, -sy, -sz],
        _ => [
            cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz,
            sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz,
            sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz,
        ],
    }
    .map(|v| TAU * v)
}
fn native_value_and_gradient(field: &Native, p: Point) -> (f64, Point) {
    let name = match field {
        Native::Builtin(name) => name.as_str(),
        Native::Struts(struts) => return struts.sample(p),
        Native::Spline(field) => return field.sample::<true>(p),
        Native::Particles(field) => return (field.value(p), field.gradient(p).unwrap_or_default()),
    };
    let [x, y, z] = p.map(|v| TAU * v);
    let [sx, sy, sz] = [x.sin(), y.sin(), z.sin()];
    let [cx, cy, cz] = [x.cos(), y.cos(), z.cos()];
    match name {
        "gyroid" => (
            sx * cy + sy * cz + sz * cx,
            [cx * cy - sz * sx, cy * cz - sx * sy, cz * cx - sy * sz].map(|v| TAU * v),
        ),
        "schwarz_p" => (cx + cy + cz, [-sx, -sy, -sz].map(|v| TAU * v)),
        _ => (
            sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz,
            [
                cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz,
                sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz,
                sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz,
            ]
            .map(|v| TAU * v),
        ),
    }
}
impl Field {
    fn check_fast(&self) -> Result<(), String> {
        if self.cancellation.load(Ordering::Relaxed) {
            self.save(CancelledError::new_err("generation cancelled"));
            return Err("generation cancelled".into());
        }
        if self.failed.load(Ordering::Acquire) {
            return Err("Python field failed".into());
        }
        // CPython handles signals on its main thread. Worker calls need only the
        // cancellation/error flags; a shared RMW counter and worker GIL checks
        // add contention without helping interruption. Coarse check() polls on
        // the caller between parallel colors, including long optimization stages.
        if THREAD_ID.with(|id| *id == self.owner)
            && SIGNAL_CHECKS.with(|checks| {
                let value = checks.get();
                checks.set(value.wrapping_add(1));
                value.is_multiple_of(8192)
            })
        {
            self.check_signals()?;
        }
        Ok(())
    }
    fn check_signals(&self) -> Result<(), String> {
        if let Err(error) = Python::attach(|py| py.check_signals()) {
            self.save(error);
            return Err("Python interrupted".into());
        }
        Ok(())
    }
    fn save(&self, error: PyErr) {
        let mut slot = self.error.lock().unwrap();
        if slot.is_none() {
            *slot = Some(error);
        }
        self.failed.store(true, Ordering::Release);
    }
    fn evaluate(&self, points: &[Point]) -> Vec<f64> {
        if self.check_fast().is_err() {
            return vec![f64::NAN; points.len()];
        }
        if let Some(name) = &self.native {
            return points.iter().map(|&p| native_value(name, p)).collect();
        }
        let mut values = Vec::with_capacity(points.len());
        for chunk in points.chunks(self.batch_size) {
            self.calls.fetch_add(1, Ordering::Relaxed);
            let result = Python::attach(|py| -> PyResult<Vec<f64>> {
                let x = chunk
                    .iter()
                    .map(|p| p[0])
                    .collect::<Vec<_>>()
                    .into_pyarray(py);
                let y = chunk
                    .iter()
                    .map(|p| p[1])
                    .collect::<Vec<_>>()
                    .into_pyarray(py);
                let z = chunk
                    .iter()
                    .map(|p| p[2])
                    .collect::<Vec<_>>()
                    .into_pyarray(py);
                let value = self.callback.as_ref().unwrap().call1(py, (x, y, z))?;
                let array = value
                    .extract::<PyReadonlyArray1<'_, f64>>(py)
                    .map_err(|_| {
                        PyTypeError::new_err("field must return a 1D float64 NumPy array")
                    })?;
                let data = array.as_array();
                if data.len() != chunk.len() {
                    return Err(PyValueError::new_err(
                        "field returned the wrong number of values",
                    ));
                }
                if data.iter().any(|v| !v.is_finite()) {
                    return Err(PyValueError::new_err("field returned nonfinite values"));
                }
                Ok(data.iter().copied().collect())
            });
            match result {
                Ok(v) => values.extend(v),
                Err(e) => {
                    self.save(e);
                    return vec![f64::NAN; points.len()];
                }
            }
        }
        values
    }
}
impl ScalarField for Field {
    fn wall_factory(&self) -> Option<&dyn meshers_core::accelerator::WallFactory> {
        match &self.native {
            Some(Native::Spline(spline)) if spline.search.is_some() => Some(spline.as_ref()),
            _ => None,
        }
    }

    fn lipschitz_bound(&self) -> Option<f64> {
        match &self.native {
            Some(Native::Struts(field)) => field.lipschitz_bound(),
            _ => None,
        }
    }

    fn value(&self, p: Point) -> f64 {
        if let Some((_, kernel, _)) = self.compiled {
            if self.check_fast().is_err() {
                return f64::NAN;
            }
            return match compiled::evaluate(kernel, p) {
                Ok(out) => out[0],
                Err(()) => {
                    self.save(PyValueError::new_err("compiled field evaluation failed"));
                    f64::NAN
                }
            };
        }
        if let Some(name) = &self.native {
            if self.check_fast().is_err() {
                return f64::NAN;
            }
            return native_value(name, p);
        }
        self.evaluate(&[p])[0]
    }
    fn values(&self, p: &[Point]) -> Vec<f64> {
        if let Some((_, kernel, _)) = self.compiled {
            let mut out = Vec::with_capacity(p.len());
            for chunk in p.chunks(4096) {
                if self.check().is_err() {
                    out.resize(p.len(), f64::NAN);
                    return out;
                }
                for &pt in chunk {
                    match compiled::evaluate(kernel, pt) {
                        Ok(res) => out.push(res[0]),
                        Err(()) => {
                            self.save(PyValueError::new_err("compiled field evaluation failed"));
                            out.resize(p.len(), f64::NAN);
                            return out;
                        }
                    }
                }
            }
            return out;
        }
        self.evaluate(p)
    }
    fn prefers_batches(&self) -> bool {
        self.compiled.is_none() && (self.native.is_none() || self.derivative.is_some())
    }
    fn gradient(&self, p: Point) -> Option<Point> {
        if let Some((kernel, _, has_gradient)) = self.compiled {
            if !has_gradient {
                return None;
            }
            if self.check_fast().is_err() {
                return Some([f64::NAN; 3]);
            }
            return Some(match compiled::evaluate(kernel, p) {
                Ok(out) => [out[1], out[2], out[3]],
                Err(()) => {
                    self.save(PyValueError::new_err("compiled gradient evaluation failed"));
                    [f64::NAN; 3]
                }
            });
        }
        if let Some(name) = self.native.as_ref().filter(|_| self.derivative.is_none()) {
            return Some(native_gradient(name, p));
        }
        self.gradients(&[p])[0]
    }
    fn gradients(&self, points: &[Point]) -> Vec<Option<Point>> {
        if self.compiled.is_some() {
            // Compiled callbacks accept scalars, not NumPy batches. Preserve
            // None for value-only kernels so the core uses native differences.
            return points.iter().map(|&p| self.gradient(p)).collect();
        }
        if let Some(name) = self.native.as_ref().filter(|_| self.derivative.is_none()) {
            return points
                .iter()
                .map(|&p| Some(native_gradient(name, p)))
                .collect();
        }
        let mut output = Vec::with_capacity(points.len());
        for chunk in points.chunks(self.batch_size.min(4096)) {
            if self.check().is_err() {
                return vec![Some([f64::NAN; 3]); points.len()];
            }
            if let Some(derivative) = &self.derivative {
                self.calls.fetch_add(1, Ordering::Relaxed);
                let result = Python::attach(|py| -> PyResult<Vec<Option<Point>>> {
                    let arrays: Vec<_> = (0..3)
                        .map(|a| {
                            chunk
                                .iter()
                                .map(|p| p[a])
                                .collect::<Vec<_>>()
                                .into_pyarray(py)
                        })
                        .collect();
                    let value = derivative.call1(py, (&arrays[0], &arrays[1], &arrays[2]))?;
                    let array = value
                        .extract::<PyReadonlyArray2<'_, f64>>(py)
                        .map_err(|_| {
                            PyTypeError::new_err(
                                "gradient must return a (N, 3) float64 NumPy array",
                            )
                        })?;
                    let a = array.as_array();
                    if a.shape() != [chunk.len(), 3] || a.iter().any(|v| !v.is_finite()) {
                        return Err(PyValueError::new_err("invalid gradient shape or values"));
                    }
                    Ok((0..chunk.len())
                        .map(|i| Some([a[[i, 0]], a[[i, 1]], a[[i, 2]]]))
                        .collect())
                });
                match result {
                    Ok(v) => output.extend(v),
                    Err(e) => {
                        self.save(e);
                        return vec![Some([f64::NAN; 3]); points.len()];
                    }
                }
            } else {
                let mut samples = Vec::with_capacity(chunk.len() * 6);
                for &p in chunk {
                    for a in 0..3 {
                        let mut lo = p;
                        let mut hi = p;
                        lo[a] -= self.step[a];
                        hi[a] += self.step[a];
                        samples.extend([lo, hi]);
                    }
                }
                let values = self.evaluate(&samples);
                output.extend(values.as_chunks::<6>().0.iter().map(|v| {
                    Some(std::array::from_fn(|a| {
                        (v[2 * a + 1] - v[2 * a]) / (2. * self.step[a])
                    }))
                }));
            }
        }
        output
    }
    fn value_and_gradient(&self, p: Point) -> (f64, Option<Point>) {
        if let Some((kernel, value_kernel, has_gradient)) = self.compiled {
            if self.check_fast().is_err() {
                return (f64::NAN, has_gradient.then_some([f64::NAN; 3]));
            }
            if has_gradient {
                return match compiled::evaluate(kernel, p) {
                    Ok(out) => (out[0], Some([out[1], out[2], out[3]])),
                    Err(()) => {
                        self.save(PyValueError::new_err("compiled field evaluation failed"));
                        (f64::NAN, Some([f64::NAN; 3]))
                    }
                };
            }
            return match compiled::evaluate(value_kernel, p) {
                Ok(out) => (out[0], None),
                Err(()) => {
                    self.save(PyValueError::new_err("compiled field evaluation failed"));
                    (f64::NAN, None)
                }
            };
        }
        if let Some(name) = self.native.as_ref().filter(|_| self.derivative.is_none()) {
            if self.check_fast().is_err() {
                return (f64::NAN, Some([f64::NAN; 3]));
            }
            let (v, g) = native_value_and_gradient(name, p);
            return (v, Some(g));
        }
        (self.value(p), self.gradient(p))
    }
    fn values_and_gradients(&self, points: &[Point]) -> (Vec<f64>, Vec<Option<Point>>) {
        if let Some((kernel, value_kernel, has_gradient)) = self.compiled {
            let mut vals = Vec::with_capacity(points.len());
            let mut grads = Vec::with_capacity(points.len());
            for chunk in points.chunks(4096) {
                if self.check_fast().is_err() {
                    vals.resize(points.len(), f64::NAN);
                    grads.resize(points.len(), has_gradient.then_some([f64::NAN; 3]));
                    return (vals, grads);
                }
                if has_gradient {
                    for &pt in chunk {
                        match compiled::evaluate(kernel, pt) {
                            Ok(out) => {
                                vals.push(out[0]);
                                grads.push(Some([out[1], out[2], out[3]]));
                            }
                            Err(()) => {
                                self.save(PyValueError::new_err(
                                    "compiled field evaluation failed",
                                ));
                                vals.resize(points.len(), f64::NAN);
                                grads.resize(points.len(), Some([f64::NAN; 3]));
                                return (vals, grads);
                            }
                        }
                    }
                } else {
                    for &pt in chunk {
                        match compiled::evaluate(value_kernel, pt) {
                            Ok(out) => {
                                vals.push(out[0]);
                                grads.push(None);
                            }
                            Err(()) => {
                                self.save(PyValueError::new_err(
                                    "compiled field evaluation failed",
                                ));
                                vals.resize(points.len(), f64::NAN);
                                grads.resize(points.len(), None);
                                return (vals, grads);
                            }
                        }
                    }
                }
            }
            return (vals, grads);
        }
        if let Some(name) = self.native.as_ref().filter(|_| self.derivative.is_none()) {
            if self.check_fast().is_err() {
                return (
                    vec![f64::NAN; points.len()],
                    vec![Some([f64::NAN; 3]); points.len()],
                );
            }
            let mut vals = Vec::with_capacity(points.len());
            let mut grads = Vec::with_capacity(points.len());
            for &pt in points {
                let (v, g) = native_value_and_gradient(name, pt);
                vals.push(v);
                grads.push(Some(g));
            }
            return (vals, grads);
        }
        (self.values(points), self.gradients(points))
    }
    fn check(&self) -> Result<(), String> {
        self.check_fast()?;
        if THREAD_ID.with(|id| *id == self.owner) {
            self.check_signals()?;
        }
        Ok(())
    }
}

fn make_field(
    py: Python<'_>,
    field: Py<PyAny>,
    gradient: Option<Py<PyAny>>,
    bounds: [Point; 2],
    cancellation: Arc<AtomicBool>,
    batch_size: usize,
) -> PyResult<Field> {
    if batch_size == 0 || batch_size > 65536 {
        return Err(PyValueError::new_err("batch_size must be 1..65536"));
    }
    let compiled = field
        .extract::<PyRef<'_, compiled::CompiledField>>(py)
        .ok()
        .map(|c| (c.kernel, c.value_kernel, c.has_gradient));
    if compiled.is_some() && gradient.is_some() {
        return Err(PyValueError::new_err(
            "supply the gradient to compile_field, not generate",
        ));
    }
    let native = if let Ok(particles) = field.extract::<PyRef<'_, particles::ParticleField>>(py) {
        if gradient.is_some() {
            return Err(PyValueError::new_err(
                "ParticleField already supplies its gradient",
            ));
        }
        Some(Native::Particles(particles.0.clone()))
    } else if let Ok(struts) = field.extract::<PyRef<'_, fields::StrutField>>(py) {
        if gradient.is_some() {
            return Err(PyValueError::new_err(
                "StrutField already supplies its gradient",
            ));
        }
        Some(Native::Struts(struts.0.clone()))
    } else if let Ok(spline) = field.extract::<PyRef<'_, spline::PeriodicSplineField>>(py) {
        if gradient.is_some() {
            return Err(PyValueError::new_err(
                "PeriodicSplineField already supplies its gradient",
            ));
        }
        Some(Native::Spline(spline.0.clone()))
    } else {
        field.extract::<String>(py).ok().map(Native::Builtin)
    };
    if let Some(Native::Builtin(name)) = &native {
        if !["gyroid", "schwarz_p", "schwarz_d"].contains(&name.as_str()) {
            return Err(PyValueError::new_err("unknown native field"));
        }
    } else if native.is_none() && !field.bind(py).is_callable() {
        return Err(PyTypeError::new_err(
            "field must be callable or a native field name",
        ));
    }
    if gradient.as_ref().is_some_and(|g| !g.bind(py).is_callable()) {
        return Err(PyTypeError::new_err("gradient must be callable"));
    }
    Ok(Field {
        compiled,
        native,
        callback: Some(field),
        derivative: gradient,
        error: Mutex::new(None),
        failed: AtomicBool::new(false),
        cancellation,
        step: std::array::from_fn(|a| (bounds[1][a] - bounds[0][a]) * 1e-5),
        calls: AtomicUsize::new(0),
        owner: std::thread::current().id(),
        batch_size,
    })
}

#[allow(clippy::too_many_arguments)]
#[pyfunction(signature = (field, gradient, bounds, cells, periodic, band, tolerance, minimum_quality, budget, passes, interior_refine_nodes, snap, threads, batch_size, cancel, adapt=None, order=1, size_field=None, halfspaces=None, regions=None, constraints=None, curved_fit=false, *, _observations=None))]
fn generate<'py>(
    py: Python<'py>,
    field: Py<PyAny>,
    gradient: Option<Py<PyAny>>,
    bounds: [Point; 2],
    cells: [usize; 3],
    periodic: [bool; 3],
    band: Option<[f64; 2]>,
    tolerance: f64,
    minimum_quality: f64,
    budget: usize,
    passes: usize,
    interior_refine_nodes: usize,
    snap: f64,
    threads: usize,
    batch_size: usize,
    cancel: Option<PyRef<'py, CancellationToken>>,
    adapt: Option<(f64, f64, f64, f64, usize, f64, f64)>,
    order: u8,
    size_field: Option<Py<PyAny>>,
    halfspaces: Option<Vec<[f64; 4]>>,
    regions: Option<Vec<u64>>,
    constraints: Option<Vec<Py<PyAny>>>,
    curved_fit: bool,
    _observations: Option<Bound<'py, PyList>>,
) -> PyResult<Bound<'py, PyDict>> {
    let capture_requested = _observations.is_some();
    if capture_requested {
        if !cfg!(feature = "experimental-surfaces") {
            return Err(PyValueError::new_err(
                "linear observations require experimental-surfaces",
            ));
        }
        if constraints.is_some() || halfspaces.is_some() || regions.is_some() {
            return Err(PyValueError::new_err(
                "linear observations require the scalar path",
            ));
        }
    }
    let regions = regions
        .map(|groups| {
            groups
                .into_iter()
                .map(|mask| {
                    implicit::intersection::ConstraintMask::try_from(mask).map_err(|_| {
                        pyo3::exceptions::PyValueError::new_err(
                            "region mask exceeds constrained capacity",
                        )
                    })
                })
                .collect::<PyResult<Vec<_>>>()
        })
        .transpose()?;
    let f = make_field(
        py,
        field,
        gradient,
        bounds,
        cancel.as_ref().map(|v| v.flag.clone()).unwrap_or_default(),
        batch_size,
    )?;
    let size = size_field
        .map(|field| make_field(py, field, None, bounds, f.cancellation.clone(), batch_size))
        .transpose()?;
    let constraints = constraints
        .map(|fields| {
            fields
                .into_iter()
                .map(|field| {
                    make_field(py, field, None, bounds, f.cancellation.clone(), batch_size)
                })
                .collect::<PyResult<Vec<_>>>()
        })
        .transpose()?;
    if constraints.is_some() && (halfspaces.is_some() || regions.is_some()) {
        return Err(PyValueError::new_err(
            "retained constraints cannot be combined with halfspaces or regions",
        ));
    }
    let options = implicit::Options {
        bounds,
        cells,
        periodic,
        region: band.map_or(implicit::Region::Negative, |[lower, upper]| {
            implicit::Region::Band { lower, upper }
        }),
        geometry_tolerance: tolerance,
        minimum_quality,
        max_tetrahedra: budget,
        optimize_passes: passes,
        interior_refine_nodes,
        snap,
        threads,
        adapt: adapt.map(
            |(min_length, max_length, gradation, layers, iterations, quality_guard, target)| {
                meshers_core::tet_adapt::Options {
                    tolerance: target,
                    min_length,
                    max_length,
                    gradation,
                    layers,
                    iterations,
                    quality_guard,
                }
            },
        ),
        order,
        curved_fit,
    };
    let start = std::time::Instant::now();
    #[cfg(feature = "experimental-surfaces")]
    let observations = Mutex::new(Vec::new());
    let result = py.detach(|| {
        #[cfg(feature = "experimental-surfaces")]
        if capture_requested {
            return implicit::generate_with_observer(
                &f,
                size.as_ref().map(|field| field as &dyn ScalarField),
                options,
                &|stage, mesh| {
                    observations.lock().unwrap().push((
                        stage,
                        meshers_core::Mesh {
                            points: mesh.points.clone(),
                            tets: mesh.tets.clone(),
                            surface: mesh.surface.clone(),
                        },
                    ));
                },
            );
        }
        if let Some(fields) = &constraints {
            let fields: Vec<&dyn ScalarField> = fields
                .iter()
                .map(|field| field as &dyn ScalarField)
                .collect();
            return implicit::generate_with_constraints(
                &f,
                size.as_ref().map(|field| field as &dyn ScalarField),
                options,
                &fields,
            );
        }
        implicit::generate_with_regions(
            &f,
            size.as_ref().map(|field| field as &dyn ScalarField),
            options,
            halfspaces.as_deref(),
            regions.as_deref(),
        )
    });
    #[cfg(feature = "experimental-surfaces")]
    if let Some(sink) = _observations {
        // Copy to Python only after the native worker has returned. Preserve
        // snapshots on failure, then propagate the original exception below.
        for (stage, mesh) in observations.into_inner().unwrap() {
            let row = PyDict::new(py);
            row.set_item("stage", stage)?;
            row.set_item("admission", "unchecked-linear-snapshot")?;
            row.set_item(
                "points",
                Array2::from_shape_vec(
                    (mesh.points.len(), 3),
                    mesh.points.into_iter().flatten().collect(),
                )
                .unwrap()
                .into_pyarray(py),
            )?;
            row.set_item(
                "tetrahedra",
                Array2::from_shape_vec(
                    (mesh.tets.len(), 4),
                    mesh.tets.into_iter().flatten().map(|i| i as i64).collect(),
                )
                .unwrap()
                .into_pyarray(py),
            )?;
            row.set_item(
                "surface",
                Array2::from_shape_vec(
                    (mesh.surface.len(), 3),
                    mesh.surface
                        .into_iter()
                        .flatten()
                        .map(|i| i as i64)
                        .collect(),
                )
                .unwrap()
                .into_pyarray(py),
            )?;
            sink.append(row)?;
        }
    }
    if let Some(error) = f.error.lock().unwrap().take() {
        return Err(error);
    }
    if let Some(field) = &size
        && let Some(error) = field.error.lock().unwrap().take()
    {
        return Err(error);
    }
    if let Some(fields) = &constraints {
        for field in fields {
            if let Some(error) = field.error.lock().unwrap().take() {
                return Err(error);
            }
        }
    }
    py.check_signals()?;
    let result = result.map_err(|e| match e {
        MeshingError::InvalidOptions(message) => PyValueError::new_err(message),
        MeshingError::GenerationFailed(message) => MeshingFailure::new_err(message),
    })?;
    mesh_dict(
        py,
        result,
        start.elapsed().as_secs_f64(),
        f.calls.load(Ordering::Relaxed),
    )
}

fn mesh_dict<'py>(
    py: Python<'py>,
    result: implicit::Output,
    seconds: f64,
    callback_calls: usize,
) -> PyResult<Bound<'py, PyDict>> {
    let output = PyDict::new(py);
    let mut result = result;
    if let Some(q) = result.quadratic.take() {
        let quadratic = PyDict::new(py);
        quadratic.set_item(
            "linear_volume",
            q.elements
                .tets
                .iter()
                .map(|tet| {
                    meshers_core::determinant(std::array::from_fn(|i| q.elements.points[tet[i]]))
                        / 6.
                })
                .sum::<f64>(),
        )?;
        quadratic.set_item(
            "points",
            Array2::from_shape_vec(
                (q.elements.points.len(), 3),
                q.elements.points.into_iter().flatten().collect(),
            )
            .unwrap()
            .into_pyarray(py),
        )?;
        quadratic.set_item(
            "tetrahedra",
            Array2::from_shape_vec(
                (q.elements.tets.len(), 10),
                q.elements
                    .tets
                    .into_iter()
                    .flatten()
                    .map(|i| i as i64)
                    .collect(),
            )
            .unwrap()
            .into_pyarray(py),
        )?;
        quadratic.set_item(
            "surface",
            Array2::from_shape_vec(
                (q.elements.surface.len(), 6),
                q.elements
                    .surface
                    .into_iter()
                    .flatten()
                    .map(|i| i as i64)
                    .collect(),
            )
            .unwrap()
            .into_pyarray(py),
        )?;
        let pairs = pyo3::types::PyList::empty(py);
        for axis in q.periodic_pairs {
            pairs.append(
                Array2::from_shape_vec(
                    (axis.len(), 2),
                    axis.into_iter().flatten().map(|i| i as i64).collect(),
                )
                .unwrap()
                .into_pyarray(py),
            )?;
        }
        quadratic.set_item("periodic_pairs", pairs)?;
        quadratic.set_item("curved_edges", q.elements.curved_edges)?;
        quadratic.set_item("straightened_edges", q.elements.straightened_edges)?;
        quadratic.set_item("partially_curved_edges", q.elements.partially_curved_edges)?;
        quadratic.set_item("minimum_jacobian_ratio", q.elements.minimum_jacobian_ratio)?;
        if let Some(fit) = q.elements.fit {
            let stats = PyDict::new(py);
            stats.set_item("selected_groups", fit.selected_groups)?;
            stats.set_item("affected_faces", fit.affected_faces)?;
            stats.set_item("accepted_steps", fit.accepted_steps)?;
            stats.set_item("moved_nodes", fit.moved_nodes)?;
            stats.set_item("initial_distance_estimate", fit.initial_distance_estimate)?;
            stats.set_item("final_distance_estimate", fit.final_distance_estimate)?;
            quadratic.set_item("fit", stats)?;
        }
        output.set_item("quadratic", quadratic)?;
    }
    let points = Array2::from_shape_vec(
        (result.mesh.points.len(), 3),
        result.mesh.points.into_iter().flatten().collect(),
    )
    .unwrap();
    let cells = Array2::from_shape_vec(
        (result.mesh.tets.len(), 4),
        result
            .mesh
            .tets
            .into_iter()
            .flatten()
            .map(|i| i as i64)
            .collect(),
    )
    .unwrap();
    let surface = Array2::from_shape_vec(
        (result.mesh.surface.len(), 3),
        result
            .mesh
            .surface
            .into_iter()
            .flatten()
            .map(|i| i as i64)
            .collect(),
    )
    .unwrap();
    output.set_item("points", points.into_pyarray(py))?;
    output.set_item("tetrahedra", cells.into_pyarray(py))?;
    output.set_item("surface", surface.into_pyarray(py))?;
    output.set_item("boundary_tags", result.boundary_tags.into_pyarray(py))?;
    let pairs = pyo3::types::PyList::empty(py);
    for axis in result.periodic_pairs {
        pairs.append(
            Array2::from_shape_vec(
                (axis.len(), 2),
                axis.into_iter().flatten().map(|i| i as i64).collect(),
            )
            .unwrap()
            .into_pyarray(py),
        )?;
    }
    output.set_item("periodic_pairs", pairs)?;
    let diagnostics = PyDict::new(py);
    if result.diagnostics.retained_constraints > 0 {
        diagnostics.set_item(
            "retained_constraints",
            result.diagnostics.retained_constraints,
        )?;
    }
    if result.diagnostics.polyhedral_constraints > 0 {
        diagnostics.set_item(
            "polyhedral_constraints",
            result.diagnostics.polyhedral_constraints,
        )?;
    }
    if result.diagnostics.polyhedral_regions > 0 {
        diagnostics.set_item("polyhedral_regions", result.diagnostics.polyhedral_regions)?;
    }
    diagnostics.set_item("empty", result.diagnostics.empty)?;
    diagnostics.set_item("volume", result.diagnostics.volume)?;
    diagnostics.set_item("minimum_mmg_quality_basis", "linear_corners")?;
    diagnostics.set_item(
        "minimum_mmg_quality",
        result.diagnostics.minimum_mmg_quality,
    )?;
    diagnostics.set_item(
        "sampled_surface_error",
        result.diagnostics.maximum_sampled_surface_error,
    )?;
    diagnostics.set_item(
        "balanced_wall_vertices",
        result.diagnostics.balanced_wall_vertices,
    )?;
    diagnostics.set_item(
        "sampled_coverage_error",
        result.diagnostics.maximum_sampled_coverage_error,
    )?;
    diagnostics.set_item(
        "elements_below_quality_01",
        result.diagnostics.elements_below_quality_01,
    )?;
    diagnostics.set_item(
        "reverted_snap_vertices",
        result.diagnostics.reverted_snap_vertices,
    )?;
    diagnostics.set_item("defeaturing_moves", result.diagnostics.defeaturing_moves)?;
    diagnostics.set_item(
        "removed_bridging_elements",
        result.diagnostics.removed_bridging_elements,
    )?;
    diagnostics.set_item("improved_elements", result.diagnostics.improved_elements)?;
    diagnostics.set_item(
        "adaptation_abandoned",
        result.diagnostics.adaptation_abandoned,
    )?;
    diagnostics.set_item(
        "refined_lattice_edges",
        result.diagnostics.refined_lattice_edges,
    )?;
    diagnostics.set_item("callback_calls", callback_calls)?;
    diagnostics.set_item(
        "inserted_interior_nodes",
        result.diagnostics.inserted_interior_nodes,
    )?;
    if let Some(stats) = &result.diagnostics.adapt {
        let adapt = PyDict::new(py);
        adapt.set_item("splits", stats.splits)?;
        adapt.set_item("collapses", stats.collapses)?;
        adapt.set_item("swaps", stats.swaps)?;
        adapt.set_item("moves", stats.moves)?;
        adapt.set_item("error_splits", stats.error_splits)?;
        adapt.set_item("maximum_error", stats.maximum_error)?;
        adapt.set_item("seconds", stats.seconds.to_vec())?;
        diagnostics.set_item("adapt", adapt)?;
    }
    diagnostics.set_item("seconds", seconds)?;
    output.set_item("diagnostics", diagnostics)?;
    Ok(output)
}

/// Shared native certificate for complete affine end traces.
#[pyfunction(signature = (planes, bounds, periodic, regions=None))]
fn _periodic_affine_traces(
    planes: Vec<[f64; 4]>,
    bounds: [[f64; 3]; 2],
    periodic: [bool; 3],
    regions: Option<Vec<meshers_core::implicit::intersection::ConstraintMask>>,
) -> bool {
    if let Some(regions) = regions {
        meshers_core::implicit::periodic_affine_region_traces(&planes, bounds, periodic, &regions)
    } else {
        meshers_core::implicit::periodic_affine_traces(&planes, bounds, periodic)
    }
}

/// Count connected solid components through shared corner triangles of conforming tets.
#[pyfunction]
#[pyo3(signature = (tetrahedra, spline=None))]
fn face_components(
    tetrahedra: PyReadonlyArray2<'_, i64>,
    spline: Option<&spline::PeriodicSplineField>,
) -> PyResult<usize> {
    use std::collections::HashMap;
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let cells = tetrahedra.as_array();
    if !matches!(cells.ncols(), 4 | 10) {
        return Err(PyValueError::new_err("expected Tet4 or Tet10 connectivity"));
    }
    let mut components = cells.nrows();
    let mut parent: Vec<_> = (0..components).collect();
    let mut join = |i, j| {
        let left = root(&mut parent, i);
        let right = root(&mut parent, j);
        if left != right {
            parent[left] = right;
            components -= 1;
        }
    };
    if let Some(field) = spline
        && field.0.search.is_some()
        && cells.ncols() == 4
    {
        let tets: Vec<_> = cells
            .rows()
            .into_iter()
            .map(|row| std::array::from_fn(|i| row[i] as usize))
            .collect();
        if meshers_core::accelerator::visit_neighbors(field.0.as_ref(), &tets, &mut join)
            .map_err(MeshingFailure::new_err)?
        {
            return Ok(components);
        }
    }
    let mut faces = HashMap::new();
    for (i, cell) in cells.rows().into_iter().enumerate() {
        for [a, b, c] in [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]] {
            let mut face = [cell[a], cell[b], cell[c]];
            face.sort_unstable();
            if let Some(j) = faces.remove(&face) {
                join(i, j);
            } else {
                faces.insert(face, i);
            }
        }
    }
    Ok(components)
}

fn indices<const N: usize>(
    array: PyReadonlyArray2<'_, i64>,
    nodes: usize,
) -> PyResult<Vec<[usize; N]>> {
    let view = array.as_array();
    if view.ncols() != N || view.iter().any(|&v| v < 0 || v as usize >= nodes) {
        return Err(PyValueError::new_err("invalid linear connectivity"));
    }
    Ok(view
        .rows()
        .into_iter()
        .map(|row| std::array::from_fn(|i| row[i] as usize))
        .collect())
}
fn array<const N: usize>(rows: Vec<[usize; N]>) -> Array2<i64> {
    Array2::from_shape_vec(
        (rows.len(), N),
        rows.into_flattened()
            .into_iter()
            .map(|v| v as i64)
            .collect(),
    )
    .unwrap()
}
/// Number the unique edges of a linear mesh in VTK Tet10/Tri6 order.
#[pyfunction]
fn edge_nodes<'py>(
    py: Python<'py>,
    nodes: usize,
    cells: PyReadonlyArray2<'py, i64>,
    faces: PyReadonlyArray2<'py, i64>,
) -> PyResult<Bound<'py, PyDict>> {
    let cells = indices(cells, nodes)?;
    let faces = indices(faces, nodes)?;
    let (ends, tets, surface) = py
        .detach(|| meshers_core::quadratic::edge_nodes(nodes, &cells, &faces))
        .map_err(PyValueError::new_err)?;
    let result = PyDict::new(py);
    result.set_item("edges", array(ends).into_pyarray(py))?;
    result.set_item("tetrahedra", array(tets).into_pyarray(py))?;
    result.set_item("surface", array(surface).into_pyarray(py))?;
    Ok(result)
}

/// Integrate current quadratic coordinates, including edits after generation.
#[pyfunction]
fn quadratic_volumes<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    tetrahedra: PyReadonlyArray2<'py, i64>,
) -> PyResult<Bound<'py, numpy::PyArray1<f64>>> {
    let points = points.as_array();
    let tetrahedra = tetrahedra.as_array();
    if points.ncols() != 3 || tetrahedra.ncols() != 10 {
        return Err(PyValueError::new_err(
            "expected (N,3) points and (M,10) tetrahedra",
        ));
    }
    let mut volumes = Vec::with_capacity(tetrahedra.nrows());
    for tet in tetrahedra.rows() {
        let mut vertices = [[0.; 3]; 10];
        for (i, &node) in tet.iter().enumerate() {
            let index = usize::try_from(node)
                .ok()
                .filter(|&index| index < points.nrows())
                .ok_or_else(|| PyValueError::new_err("tetrahedron node index out of bounds"))?;
            vertices[i] = std::array::from_fn(|axis| points[[index, axis]]);
            if vertices[i].iter().any(|value| !value.is_finite()) {
                return Err(PyValueError::new_err(
                    "tetrahedron coordinates must be finite",
                ));
            }
        }
        volumes.push(meshers_core::quadratic::signed_volume(&vertices));
    }
    Ok(volumes.into_pyarray(py))
}

/// Return the available native CPU worker count.
#[pyfunction]
fn available_threads() -> usize {
    meshers_core::available_threads()
}

#[pyfunction]
fn automatic_threads(cells: [usize; 3]) -> usize {
    meshers_core::automatic_threads(cells)
}

#[pymodule(gil_used = true)]
fn _meshers(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("IMPLICIT_API_VERSION", 1)?;
    m.add("ADAPTIVE_POLYHEDRAL", true)?;
    m.add("PERIODIC_POLYHEDRAL", true)?;
    m.add("PERIODIC_AFFINE_REGIONS", true)?;
    m.add("POLYHEDRAL_REGIONS", true)?;
    m.add("RETAINED_INTERSECTIONS", true)?;
    m.add("SDF_INTERSECTIONS", true)?;
    m.add("ADAPTIVE_RETAINED_INTERSECTIONS", true)?;
    m.add(
        "MAX_CONSTRAINTS",
        meshers_core::implicit::intersection::MAX_CONSTRAINTS,
    )?;
    m.add_function(wrap_pyfunction!(available_threads, m)?)?;
    m.add_function(wrap_pyfunction!(automatic_threads, m)?)?;
    m.add_function(wrap_pyfunction!(cad::mesh_cad_prism, m)?)?;
    m.add_function(wrap_pyfunction!(cad::generate_assembly, m)?)?;
    m.add_function(wrap_pyfunction!(cad::generate_cad, m)?)?;
    m.add_function(wrap_pyfunction!(cad::generate_cad_surface, m)?)?;
    m.add_function(wrap_pyfunction!(cad::mesh_cad_revolution, m)?)?;
    m.add_function(wrap_pyfunction!(face_components, m)?)?;
    m.add_function(wrap_pyfunction!(edge_nodes, m)?)?;
    m.add_function(wrap_pyfunction!(laguerre::partition_laguerre, m)?)?;
    m.add_function(wrap_pyfunction!(quadratic_volumes, m)?)?;
    m.add_function(wrap_pyfunction!(_periodic_affine_traces, m)?)?;
    m.add_class::<spline::PeriodicSplineField>()?;
    m.add_class::<fields::StrutField>()?;
    m.add_class::<particles::ParticleBuilder>()?;
    m.add_class::<particles::ParticleField>()?;
    m.add("NO_PARTICLE", meshers_core::fields::NO_PARTICLE)?;
    m.add_function(wrap_pyfunction!(particles::remesh_patches, m)?)?;
    m.add_class::<compiled::CompiledField>()?;
    m.add_function(wrap_pyfunction!(compiled::compile_graph, m)?)?;
    m.add_function(wrap_pyfunction!(generate, m)?)?;
    m.add_function(wrap_pyfunction!(intersection::generate_intersection, m)?)?;
    m.add_function(wrap_pyfunction!(intersection::adapt_intersection, m)?)?;
    m.add_function(wrap_pyfunction!(surface::generate_surface, m)?)?;
    #[cfg(feature = "experimental-surfaces")]
    {
        m.add("_LINEAR_OBSERVATIONS", true)?;
    }
    m.add_class::<CancellationToken>()?;
    m.add("MeshingError", m.py().get_type::<MeshingFailure>())?;
    m.add("CancelledError", m.py().get_type::<CancelledError>())?;
    Ok(())
}
