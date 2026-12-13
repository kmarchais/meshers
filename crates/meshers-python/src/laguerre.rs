use super::{MeshingFailure, array, indices};
use meshers_core::{MeshingError, Point, fields::interface_faces, laguerre};
use numpy::{IntoPyArray, PyReadonlyArray1, PyReadonlyArray2, ndarray::Array2};
use pyo3::{exceptions::PyValueError, prelude::*, types::PyDict};

fn coordinates(input: PyReadonlyArray2<'_, f64>) -> PyResult<Vec<Point>> {
    let a = input.as_array();
    if a.ncols() != 3 {
        return Err(PyValueError::new_err(
            "expected three Cartesian coordinates",
        ));
    }
    Ok(a.rows().into_iter().map(|p| [p[0], p[1], p[2]]).collect())
}

#[allow(
    clippy::too_many_arguments,
    reason = "borrow NumPy arrays separately at the Python boundary"
)]
#[pyfunction]
pub(super) fn partition_laguerre<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    cells: PyReadonlyArray2<'py, i64>,
    faces: PyReadonlyArray2<'py, i64>,
    sites: PyReadonlyArray2<'py, f64>,
    weights: PyReadonlyArray1<'py, f64>,
    images: ([bool; 3], usize, Option<f64>),
    improvement: Option<(PyReadonlyArray1<'py, u32>, f64)>,
) -> PyResult<Bound<'py, PyDict>> {
    let points = coordinates(points)?;
    let cells = indices(cells, points.len())?;
    let faces = indices(faces, points.len())?;
    let sites = coordinates(sites)?;
    let weights = weights.as_array().to_vec();
    let options = improvement.map(|(tags, budget)| (tags.as_array().to_vec(), budget));
    let (mesh, interfaces, pairs) = py
        .detach(|| {
            let (periodic, count, target) = images;
            if count == 0 || count > sites.len() {
                return Err(MeshingError::InvalidOptions("invalid site count".into()));
            }
            let mut partition =
                laguerre::partition_images(&points, &cells, &faces, &sites, &weights, periodic)?;
            match (options, target) {
                (Some((tags, budget)), Some(target)) => {
                    partition.improve_targeted(&tags, budget, target)?;
                }
                (Some((tags, budget)), None) => {
                    partition.improve(&tags, budget)?;
                }
                (None, Some(target)) => {
                    partition.improve_diagonals(target)?;
                }
                (None, None) => {}
            }
            let pairs = partition.periodic_pairs()?;
            for id in &mut partition.regions {
                *id %= count as u32;
            }
            let faces = interface_faces(&partition.tetrahedra, &partition.regions, &pairs)?;
            Ok((partition, faces, pairs))
        })
        .map_err(|e| match e {
            MeshingError::InvalidOptions(msg) => PyValueError::new_err(msg),
            MeshingError::GenerationFailed(msg) => MeshingFailure::new_err(msg),
        })?;
    let d = PyDict::new(py);
    d.set_item("periodic_pairs", pairs.map(|v| array(v).into_pyarray(py)))?;
    let xyz = Array2::from_shape_vec((mesh.points.len(), 3), mesh.points.into_flattened()).unwrap();
    d.set_item("points", xyz.into_pyarray(py))?;
    d.set_item("tetrahedra", array(mesh.tetrahedra).into_pyarray(py))?;
    d.set_item("surface", array(mesh.surface).into_pyarray(py))?;
    d.set_item("surface_parents", mesh.surface_parents.into_pyarray(py))?;
    d.set_item("regions", mesh.regions.into_pyarray(py))?;
    let pairs = Array2::from_shape_vec(
        (interfaces.len(), 2),
        interfaces.iter().flat_map(|f| f.regions).collect(),
    )
    .unwrap();
    d.set_item("interface_regions", pairs.into_pyarray(py))?;
    d.set_item(
        "interfaces",
        array(interfaces.into_iter().map(|f| f.nodes).collect()).into_pyarray(py),
    )?;
    Ok(d)
}
