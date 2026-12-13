use std::path::PathBuf;

use meshers_cad::{Cells, Options, Surface, SurfaceOptions};
use meshers_core::cad::{
    CadMesh, Meridian, PrismProfile, mesh_prism_with_corner_sizing, mesh_prism_with_rim_growth,
    mesh_revolution_with_phase,
};
use numpy::{Element, IntoPyArray, PyArray2, ndarray::Array2};
use pyo3::{
    exceptions::{PyOSError, PyValueError},
    prelude::*,
    types::PyDict,
};

fn cad_error(error: String) -> PyErr {
    if let Some(message) = error.strip_prefix("meshing failed: ") {
        crate::MeshingFailure::new_err(message.to_owned())
    } else if let Some(message) = error.strip_prefix("CAD I/O: ") {
        PyOSError::new_err(message.to_owned())
    } else {
        PyValueError::new_err(error)
    }
}

fn load_bridge(path: &std::path::Path) -> PyResult<()> {
    // SAFETY: The Python package supplies the path to its matching bundled bridge.
    unsafe { meshers_cad::load_wheel_bridge(path) }.map_err(cad_error)
}

fn matrix<T: Element, const N: usize>(py: Python<'_>, rows: Vec<[T; N]>) -> Bound<'_, PyArray2<T>> {
    Array2::from_shape_vec((rows.len(), N), rows.into_flattened())
        .expect("fixed-width rows")
        .into_pyarray(py)
}

fn indices<const N: usize>(py: Python<'_>, rows: Vec<[usize; N]>) -> Bound<'_, PyArray2<i64>> {
    matrix(
        py,
        rows.into_iter().map(|row| row.map(|i| i as i64)).collect(),
    )
}

#[pyfunction(signature=(path, method, size, max_tetrahedra, order, chord_tolerance, axial_layers, rim_growth, reentrant_sizing, bridge_path))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn generate_cad<'py>(
    py: Python<'py>,
    path: PathBuf,
    method: &str,
    size: f64,
    max_tetrahedra: usize,
    order: usize,
    chord_tolerance: Option<f64>,
    axial_layers: Option<usize>,
    rim_growth: Option<f64>,
    reentrant_sizing: Option<(f64, f64)>,
    bridge_path: PathBuf,
) -> PyResult<Bound<'py, PyDict>> {
    let options = Options {
        method: method.parse().map_err(cad_error)?,
        size,
        max_tetrahedra,
        order,
        chord_tolerance,
        axial_layers,
        rim_growth,
        reentrant_sizing,
    };
    load_bridge(&bridge_path)?;
    let mesh = py
        .detach(|| meshers_cad::generate(&path, &options))
        .map_err(cad_error)?;
    let output = PyDict::new(py);
    output.set_item("points", matrix(py, mesh.points))?;
    output.set_item(
        "cells",
        match mesh.cells {
            Cells::Tet4(rows) => indices(py, rows),
            Cells::Tet10(rows) => indices(py, rows),
            Cells::Hex8(rows) => indices(py, rows),
        },
    )?;
    output.set_item(
        "surface",
        match mesh.surface {
            Surface::Tri3(rows) => indices(py, rows),
            Surface::Tri6(rows) => indices(py, rows),
            Surface::Quad4(rows) => indices(py, rows),
        },
    )?;
    output.set_item("boundary_tags", mesh.boundary_tags.into_pyarray(py))?;
    output.set_item(
        "constraint_masks",
        mesh.constraint_masks.map(|masks| masks.into_pyarray(py)),
    )?;
    output.set_item("constraint_names", mesh.constraint_names)?;
    output.set_item(
        "diagnostics",
        serde_json::Value::Object(mesh.diagnostics).to_string(),
    )?;
    Ok(output)
}

#[pyfunction(signature=(path, size, tolerance, min_size, gradation, iterations, feature_angle, max_triangles, bridge_path))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn generate_cad_surface<'py>(
    py: Python<'py>,
    path: PathBuf,
    size: f64,
    tolerance: Option<f64>,
    min_size: Option<f64>,
    gradation: f64,
    iterations: usize,
    feature_angle: f64,
    max_triangles: usize,
    bridge_path: PathBuf,
) -> PyResult<Bound<'py, PyDict>> {
    let options = SurfaceOptions {
        size,
        tolerance,
        min_size,
        gradation,
        iterations,
        feature_angle,
        max_triangles,
    };
    load_bridge(&bridge_path)?;
    let mesh = py
        .detach(|| meshers_cad::generate_surface(&path, &options))
        .map_err(cad_error)?;
    let output = PyDict::new(py);
    output.set_item("points", matrix(py, mesh.points))?;
    output.set_item("triangles", indices(py, mesh.triangles))?;
    output.set_item("face_tags", mesh.face_tags.into_pyarray(py))?;
    output.set_item(
        "diagnostics",
        serde_json::Value::Object(mesh.diagnostics).to_string(),
    )?;
    Ok(output)
}

#[pyfunction(signature=(origin, u, v, sweep, xy, segments, side_tags, cap_tags, size, max_tetrahedra, cylinders=None, axial_layers=None, graded_planar_tags=None, lattice=false, rim_growth=None, corner_sizing=None))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn mesh_cad_prism<'py>(
    py: Python<'py>,
    origin: [f64; 3],
    u: [f64; 3],
    v: [f64; 3],
    sweep: [f64; 3],
    xy: Vec<[f64; 2]>,
    segments: Vec<[usize; 2]>,
    side_tags: Vec<u32>,
    cap_tags: [u32; 2],
    size: f64,
    max_tetrahedra: usize,
    cylinders: Option<Vec<(u32, [f64; 3], f64)>>,
    axial_layers: Option<usize>,
    graded_planar_tags: Option<Vec<u32>>,
    lattice: bool,
    rim_growth: Option<f64>,
    corner_sizing: Option<(Vec<usize>, f64, f64)>,
) -> PyResult<Bound<'py, PyDict>> {
    let profile = PrismProfile {
        origin,
        u,
        v,
        sweep,
        xy,
        segments,
        side_tags,
        cap_tags,
    };
    let graded = graded_planar_tags.is_some();
    if lattice && cylinders.is_some() {
        return Err(crate::MeshingFailure::new_err(
            "lattice-prism requires Tet4",
        ));
    }
    let result = py
        .detach(|| {
            if let Some((indices, tip, growth)) = &corner_sizing {
                if graded || lattice || rim_growth.is_some() {
                    return Err("corner sizing requires a plain prism".into());
                }
                return mesh_prism_with_corner_sizing(
                    profile,
                    size,
                    max_tetrahedra,
                    axial_layers,
                    indices,
                    *tip,
                    *growth,
                );
            }
            mesh_prism_with_rim_growth(
                profile,
                size,
                max_tetrahedra,
                axial_layers,
                graded_planar_tags.as_deref(),
                lattice,
                rim_growth,
            )
        })
        .map_err(crate::MeshingFailure::new_err)?;
    if let Some(cylinders) = cylinders {
        let height = sweep.iter().map(|x| x * x).sum::<f64>().sqrt();
        let q = py
            .detach(|| {
                meshers_core::cad::curve_sweep_cylinders(
                    &result,
                    sweep.map(|x| x / height),
                    &cylinders,
                    graded,
                )
            })
            .map_err(crate::MeshingFailure::new_err)?;
        if q.partially_curved_edges + q.straightened_edges > 0 {
            return Err(crate::MeshingFailure::new_err(
                "Prism projection requires finer spacing for a valid Tet10 mapping",
            ));
        }
        return quadratic_dict(py, result, q);
    }
    mesh_dict(py, result)
}

#[pyfunction(signature=(origin, axis, radial, rz, segments, side_tags, seam_angles, size, max_tetrahedra, minimum_sectors, torus=None, quadratic_sleeve=false, phases=None))]
#[allow(clippy::too_many_arguments)]
pub(crate) fn mesh_cad_revolution<'py>(
    py: Python<'py>,
    origin: [f64; 3],
    axis: [f64; 3],
    radial: [f64; 3],
    rz: Vec<[f64; 2]>,
    segments: Vec<[usize; 2]>,
    side_tags: Vec<u32>,
    seam_angles: Vec<f64>,
    size: f64,
    max_tetrahedra: usize,
    minimum_sectors: usize,
    torus: Option<[f64; 3]>,
    quadratic_sleeve: bool,
    phases: Option<Vec<f64>>,
) -> PyResult<Bound<'py, PyDict>> {
    let meridian = Meridian {
        origin,
        axis,
        radial,
        rz,
        segments,
        side_tags,
        seam_angles,
    };
    let result = py
        .detach(|| {
            mesh_revolution_with_phase(
                meridian,
                size,
                max_tetrahedra,
                minimum_sectors,
                phases.as_deref().unwrap_or_default(),
            )
        })
        .map_err(crate::MeshingFailure::new_err)?;
    if let Some(parameters) = torus {
        let q = py
            .detach(|| meshers_core::cad::curve_torus(&result, origin, axis, parameters))
            .map_err(crate::MeshingFailure::new_err)?;
        return quadratic_dict(py, result, q);
    }
    if quadratic_sleeve {
        let q = py
            .detach(|| meshers_core::cad::curve_sleeve(&result, origin, axis))
            .map_err(crate::MeshingFailure::new_err)?;
        return quadratic_dict(py, result, q);
    }
    mesh_dict(py, result)
}

fn quadratic_dict<'py>(
    py: Python<'py>,
    linear: CadMesh,
    q: meshers_core::quadratic::Quadratic,
) -> PyResult<Bound<'py, PyDict>> {
    let volume: f64 = q
        .tets
        .iter()
        .map(|t| meshers_core::quadratic::signed_volume(&t.map(|i| q.points[i])))
        .sum();
    let diagnostics = PyDict::new(py);
    diagnostics.set_item("linear_volume", linear.volume)?;
    diagnostics.set_item("minimum_jacobian_ratio", q.minimum_jacobian_ratio)?;
    diagnostics.set_item("curved_edges", q.curved_edges)?;
    diagnostics.set_item("partially_curved_edges", q.partially_curved_edges)?;
    diagnostics.set_item("straightened_edges", q.straightened_edges)?;
    diagnostics.set_item("volume", volume)?;
    diagnostics.set_item("minimum_mmg_quality", linear.minimum_mmg_quality)?;
    diagnostics.set_item("layers", linear.layers)?;
    arrays(
        py,
        q.points,
        q.tets,
        q.surface,
        linear.boundary_tags,
        diagnostics,
    )
}

fn mesh_dict(py: Python<'_>, result: CadMesh) -> PyResult<Bound<'_, PyDict>> {
    let diagnostics = PyDict::new(py);
    diagnostics.set_item("volume", result.volume)?;
    diagnostics.set_item("minimum_mmg_quality", result.minimum_mmg_quality)?;
    diagnostics.set_item("layers", result.layers)?;
    arrays(
        py,
        result.mesh.points,
        result.mesh.tets,
        result.mesh.surface,
        result.boundary_tags,
        diagnostics,
    )
}

fn arrays<'py, const N: usize, const F: usize>(
    py: Python<'py>,
    points: Vec<[f64; 3]>,
    cells: Vec<[usize; N]>,
    surface: Vec<[usize; F]>,
    tags: Vec<u32>,
    diagnostics: Bound<'py, PyDict>,
) -> PyResult<Bound<'py, PyDict>> {
    let output = PyDict::new(py);
    output.set_item("points", matrix(py, points))?;
    output.set_item("tetrahedra", indices(py, cells))?;
    output.set_item("surface", indices(py, surface))?;
    output.set_item("boundary_tags", tags.into_pyarray(py))?;
    output.set_item("diagnostics", diagnostics)?;
    Ok(output)
}

#[pyfunction]
pub(crate) fn generate_assembly<'py>(
    py: Python<'py>,
    path: PathBuf,
    size: f64,
    max_tetrahedra: usize,
    bridge_path: PathBuf,
) -> PyResult<Bound<'py, PyDict>> {
    load_bridge(&bridge_path)?;
    let m = py
        .detach(|| meshers_cad::generate_assembly(&path, size, max_tetrahedra))
        .map_err(cad_error)?;
    let d = PyDict::new(py);
    d.set_item("points", matrix(py, m.points))?;
    d.set_item("tetrahedra", indices(py, m.tetrahedra))?;
    d.set_item("solid_ids", m.solid_ids.into_pyarray(py))?;
    d.set_item("surface", indices(py, m.surface))?;
    d.set_item("boundary_tags", m.boundary_tags.into_pyarray(py))?;
    d.set_item("interfaces", indices(py, m.interfaces))?;
    d.set_item("interface_solids", matrix(py, m.interface_solids))?;
    d.set_item("interface_tags", matrix(py, m.interface_tags))?;
    Ok(d)
}
