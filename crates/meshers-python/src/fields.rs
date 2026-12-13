use meshers_core::fields;
use numpy::{AllowTypeChange, IntoPyArray, PyArray1, PyArrayLike2, PyArrayLike3};
use pyo3::{exceptions::PyValueError, prelude::*};
use std::sync::Arc;

/// Round segments with a common radius and an optional smooth junction blend.
#[pyclass(frozen, skip_from_py_object)]
pub(super) struct StrutField(pub Arc<fields::StrutField>);

#[pymethods]
impl StrutField {
    #[new]
    #[pyo3(signature=(segments, radius, *, blend=0.0))]
    fn new(
        segments: PyArrayLike3<'_, f64, AllowTypeChange>,
        radius: f64,
        blend: f64,
    ) -> PyResult<Self> {
        let rows = segments.as_array();
        if rows.shape()[1..] != [2, 3] {
            return Err(PyValueError::new_err(
                "expected segments of shape (N, 2, 3)",
            ));
        }
        let edges = rows
            .outer_iter()
            .map(|edge| std::array::from_fn(|i| std::array::from_fn(|j| edge[[i, j]])))
            .collect();
        fields::StrutField::new(edges, radius, blend)
            .map(|field| Self(Arc::new(field)))
            .map_err(|error| PyValueError::new_err(error.to_string()))
    }

    fn values<'py>(
        &self,
        py: Python<'py>,
        points: PyArrayLike2<'py, f64, AllowTypeChange>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let rows = points.as_array();
        if rows.ncols() != 3 {
            return Err(PyValueError::new_err("expected points of shape (N, 3)"));
        }
        Ok(rows
            .outer_iter()
            .map(|p| self.0.sample([p[0], p[1], p[2]]).0)
            .collect::<Vec<_>>()
            .into_pyarray(py))
    }

    fn gradient(&self, x: f64, y: f64, z: f64) -> [f64; 3] {
        self.0.sample([x, y, z]).1
    }
}
