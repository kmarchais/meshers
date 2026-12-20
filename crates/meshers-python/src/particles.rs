use meshers_core::{MeshingError, Point, fields::*, implicit::ScalarField, patch_remesh};
use numpy::{IntoPyArray, PyReadonlyArray3, ndarray::Array2};
use pyo3::{exceptions::PyValueError, prelude::*, types::PyDict};
use std::sync::Arc;

fn invalid(e: MeshingError) -> PyErr {
    PyValueError::new_err(e.to_string())
}

/// Build an immutable field from spheres and instances of sampled level sets.
#[pyclass(skip_from_py_object)]
pub(super) struct ParticleBuilder(ParticleSetBuilder);

#[pymethods]
impl ParticleBuilder {
    #[new]
    fn new() -> Self {
        Self(ParticleSetBuilder::default())
    }
    #[pyo3(signature=(centers,radii,ids=None))]
    fn add_spheres(
        &mut self,
        centers: Vec<Point>,
        radii: Vec<f64>,
        ids: Option<Vec<u32>>,
    ) -> PyResult<()> {
        self.0
            .add_spheres(&centers, &radii, ids.as_deref())
            .map_err(invalid)
    }
    /// Samples are indexed by x, y, z. Grid boundary values must be positive.
    fn add_shape(
        &mut self,
        samples: PyReadonlyArray3<'_, f64>,
        origin: Point,
        spacing: Point,
    ) -> PyResult<usize> {
        let a = samples.as_array();
        let (x, y, z) = a.dim();
        let grid = SampledGrid::new(
            GridSamples::F64(a.iter().copied().collect()),
            GridOrder::KFastest,
            [x, y, z],
            origin,
            spacing,
        )
        .map_err(invalid)?;
        Ok(self.0.add_shape(grid))
    }
    #[pyo3(signature=(shape,rotations,translations,ids=None))]
    fn add_instances(
        &mut self,
        shape: usize,
        rotations: Vec<[Point; 3]>,
        translations: Vec<Point>,
        ids: Option<Vec<u32>>,
    ) -> PyResult<()> {
        self.0
            .add_instances(shape, &rotations, &translations, ids.as_deref())
            .map_err(invalid)
    }
    fn set_periodic(&mut self, bounds: [Point; 2], periodic: [bool; 3]) -> PyResult<()> {
        self.0.set_periodic(bounds, periodic).map_err(invalid)
    }
    fn build(&self, py: Python<'_>) -> PyResult<ParticleField> {
        py.detach(|| self.0.build())
            .map(|p| ParticleField(Arc::new(p)))
            .map_err(invalid)
    }
}

/// Beyond reach, nearest returns the capped value and NO_PARTICLE.
#[pyclass(frozen, skip_from_py_object)]
pub(super) struct ParticleField(pub Arc<ParticleSet>);

#[pymethods]
impl ParticleField {
    #[getter]
    fn reach(&self) -> f64 {
        self.0.reach()
    }
    fn __len__(&self) -> usize {
        self.0.len()
    }
    fn nearest(&self, py: Python<'_>, points: Vec<Point>) -> (Vec<f64>, Vec<u32>) {
        py.detach(|| self.0.nearest_batch(&points))
    }
    fn gradient(&self, point: Point) -> Point {
        self.0.gradient(point).unwrap_or_default()
    }
}

/// Remesh tagged triangles at a uniform target edge length.
#[pyfunction]
#[pyo3(signature=(points,triangles,patches,length,*,iterations=10,feature_angle=0.))]
pub(super) fn remesh_patches<'py>(
    py: Python<'py>,
    points: Vec<Point>,
    triangles: Vec<[usize; 3]>,
    patches: Vec<u32>,
    length: f64,
    iterations: usize,
    feature_angle: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let input = patch_remesh::PatchSurface {
        points,
        triangles,
        patches,
    };
    let options = patch_remesh::Options {
        iterations,
        feature_angle,
        ..patch_remesh::Options::uniform(length)
    };
    let (mesh, r) = py
        .detach(|| patch_remesh::remesh(&input, &options))
        .map_err(|e| match e {
            MeshingError::InvalidOptions(m) => PyValueError::new_err(m),
            MeshingError::GenerationFailed(m) => crate::MeshingFailure::new_err(m),
        })?;
    let out = PyDict::new(py);
    let coords =
        Array2::from_shape_vec((mesh.points.len(), 3), mesh.points.into_flattened()).unwrap();
    out.set_item("points", coords.into_pyarray(py))?;
    out.set_item("triangles", crate::array(mesh.triangles).into_pyarray(py))?;
    out.set_item("patches", mesh.patches.into_pyarray(py))?;
    let report = PyDict::new(py);
    report.set_item("splits", r.splits)?;
    report.set_item("collapses", r.collapses)?;
    report.set_item("flips", r.flips)?;
    report.set_item("corners", r.corners)?;
    report.set_item("feature_edges", r.feature_edges)?;
    report.set_item("minimum_quality", r.minimum_quality)?;
    report.set_item("maximum_error", r.maximum_error)?;
    report.set_item("maximum_coverage_error", r.maximum_coverage_error)?;
    report.set_item("volume", r.volume)?;
    out.set_item("diagnostics", report)?;
    Ok(out)
}
