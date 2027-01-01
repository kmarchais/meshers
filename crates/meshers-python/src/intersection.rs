//! Python handoff to the constrained native mesher; Python assembles named metadata.
use super::*;
use meshers_core::implicit::intersection;

/// Immutable cell targets with a spatial index, callable like a NumPy field.
#[pyclass(frozen, skip_from_py_object)]
pub(super) struct CellSizeField(implicit::CellSizeField);

#[pymethods]
impl CellSizeField {
    #[new]
    fn new(
        py: Python<'_>,
        points: PyReadonlyArray2<'_, f64>,
        cells: PyReadonlyArray2<'_, i64>,
        lengths: PyReadonlyArray1<'_, f64>,
        outside: f64,
    ) -> PyResult<Self> {
        let points = points.as_array();
        let cells = cells.as_array();
        let lengths = lengths.as_array();
        if points.ncols() != 3 || cells.ncols() != 4 || cells.nrows() != lengths.len() {
            return Err(PyValueError::new_err("expected one length per Tet4 cell"));
        }
        let mut samples = Vec::with_capacity(cells.nrows());
        for (row, &length) in cells.rows().into_iter().zip(lengths) {
            let mut corners = [[0.; 3]; 4];
            for (p, &index) in corners.iter_mut().zip(row) {
                let i = usize::try_from(index)
                    .ok()
                    .filter(|&i| i < points.nrows())
                    .ok_or_else(|| PyValueError::new_err("cell connectivity is out of bounds"))?;
                *p = std::array::from_fn(|a| points[[i, a]]);
            }
            samples.push((corners, length));
        }
        py.detach(|| implicit::CellSizeField::new(samples, outside))
            .map(Self)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    fn __call__<'py>(
        &self,
        py: Python<'py>,
        x: PyReadonlyArray1<'py, f64>,
        y: PyReadonlyArray1<'py, f64>,
        z: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, numpy::PyArray1<f64>>> {
        let (x, y, z) = (x.as_array(), y.as_array(), z.as_array());
        if x.len() != y.len() || x.len() != z.len() {
            return Err(PyValueError::new_err("coordinate lengths must match"));
        }
        let points: Vec<Point> = (0..x.len()).map(|i| [x[i], y[i], z[i]]).collect();
        if points.iter().flatten().any(|v| !v.is_finite()) {
            return Err(PyValueError::new_err("nonfinite query coordinates"));
        }
        Ok(py.detach(|| self.0.values(&points)).into_pyarray(py))
    }
}

#[allow(clippy::too_many_arguments)]
#[pyfunction(signature = (fields, points, tetrahedra, masks, bounds, tolerance, minimum_quality, budget, passes, adapt, seed_tolerance, batch_size, cancel, size_field=None))]
pub(super) fn adapt_intersection<'py>(
    py: Python<'py>,
    fields: Vec<Py<PyAny>>,
    points: PyReadonlyArray2<'py, f64>,
    tetrahedra: PyReadonlyArray2<'py, i64>,
    masks: PyReadonlyArray1<'py, u32>,
    bounds: [Point; 2],
    tolerance: f64,
    minimum_quality: f64,
    budget: usize,
    passes: usize,
    adapt: (f64, f64, f64, f64, usize, f64, f64),
    seed_tolerance: f64,
    batch_size: usize,
    cancel: Option<PyRef<'py, CancellationToken>>,
    size_field: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let points = points.as_array();
    let tetrahedra = tetrahedra.as_array();
    let masks = masks.as_array();
    if points.ncols() != 3
        || tetrahedra.ncols() != 4
        || masks.len() != points.nrows()
        || points.nrows() > budget
        || tetrahedra.nrows() > budget
        || !(1..=65536).contains(&batch_size)
        || masks
            .iter()
            .any(|&m| u64::from(m) > intersection::ConstraintMask::MAX as u64)
    {
        return Err(PyValueError::new_err(
            "invalid bounded Tet4 seed arrays, masks or batch size",
        ));
    }
    let tets = tetrahedra
        .rows()
        .into_iter()
        .map(|row| {
            let mut tet = [0; 4];
            for (k, &v) in row.iter().enumerate() {
                tet[k] = usize::try_from(v)
                    .ok()
                    .filter(|&v| v < points.nrows())
                    .ok_or_else(|| PyValueError::new_err("seed connectivity is out of bounds"))?;
            }
            Ok(tet)
        })
        .collect::<PyResult<Vec<_>>>()?;
    let seed = meshers_core::Mesh {
        points: points
            .rows()
            .into_iter()
            .map(|p| [p[0], p[1], p[2]])
            .collect(),
        tets,
        surface: Vec::new(),
    };
    let masks: Vec<_> = masks
        .iter()
        .map(|&m| m as intersection::ConstraintMask)
        .collect();
    let flag = cancel.as_ref().map(|v| v.flag.clone()).unwrap_or_default();
    let fields = fields
        .into_iter()
        .map(|f| make_field(py, f, None, bounds, flag.clone(), batch_size))
        .collect::<PyResult<Vec<_>>>()?;
    let refs: Vec<&dyn ScalarField> = fields.iter().map(|f| f as &dyn ScalarField).collect();
    let size = size_field
        .map(|field| make_field(py, field, None, bounds, flag, batch_size))
        .transpose()?;
    let (min_length, max_length, gradation, layers, iterations, quality_guard, target) = adapt;
    let options = implicit::Options {
        bounds,
        geometry_tolerance: tolerance,
        minimum_quality,
        max_tetrahedra: budget,
        optimize_passes: passes,
        adapt: Some(meshers_core::tet_adapt::Options {
            tolerance: target,
            min_length,
            max_length,
            gradation,
            layers,
            iterations,
            quality_guard,
        }),
        ..Default::default()
    };
    let start = std::time::Instant::now();
    let result = py.detach(|| {
        implicit::adapt_intersection_with_size(
            &refs,
            &seed,
            &masks,
            options,
            seed_tolerance,
            size.as_ref().map(|field| field as &dyn ScalarField),
        )
    });
    for field in fields.iter().chain(&size) {
        if let Some(error) = field.error.lock().unwrap().take() {
            return Err(error);
        }
    }
    py.check_signals()?;
    let (result, masks) = result.map_err(|e| match e {
        MeshingError::InvalidOptions(s) => PyValueError::new_err(s),
        MeshingError::GenerationFailed(s) => MeshingFailure::new_err(s),
    })?;
    let output = super::mesh_dict(
        py,
        result,
        start.elapsed().as_secs_f64(),
        fields
            .iter()
            .chain(&size)
            .map(|f| f.calls.load(Ordering::Relaxed))
            .sum(),
    )?;
    output.set_item("constraint_masks", masks.into_pyarray(py))?;
    Ok(output)
}

#[allow(clippy::too_many_arguments)]
#[pyfunction]
pub(super) fn generate_intersection<'py>(
    py: Python<'py>,
    fields: Vec<Py<PyAny>>,
    mapping: Option<Vec<Py<PyAny>>>,
    bounds: [Point; 2],
    cells: [usize; 3],
    periodic: [bool; 3],
    closed: [bool; 3],
    minimum_quality: f64,
    budget: usize,
    passes: usize,
    snap: f64,
    batch_size: usize,
    cancel: Option<PyRef<'py, CancellationToken>>,
) -> PyResult<Bound<'py, PyDict>> {
    let flag = cancel.as_ref().map(|v| v.flag.clone()).unwrap_or_default();
    let fields = fields
        .into_iter()
        .map(|f| make_field(py, f, None, bounds, flag.clone(), batch_size))
        .collect::<PyResult<Vec<_>>>()?;
    let mapping = mapping
        .map(|fs| {
            fs.into_iter()
                .map(|f| make_field(py, f, None, bounds, flag.clone(), batch_size))
                .collect::<PyResult<Vec<_>>>()
        })
        .transpose()?;
    if mapping.as_ref().is_some_and(|fs| fs.len() != 3) {
        return Err(PyValueError::new_err(
            "coordinate map needs three components",
        ));
    }
    let refs: Vec<&dyn ScalarField> = fields.iter().map(|f| f as &dyn ScalarField).collect();
    let map = |p: Point| {
        mapping
            .as_ref()
            .map_or(p, |fs| std::array::from_fn(|a| fs[a].value(p)))
    };
    let start = std::time::Instant::now();
    let result = py.detach(|| {
        intersection::generate_closed(
            &refs,
            map,
            implicit::Options {
                bounds,
                cells,
                periodic,
                snap,
                minimum_quality,
                max_tetrahedra: budget,
                optimize_passes: passes,
                geometry_tolerance: 0.,
                ..Default::default()
            },
            closed,
        )
    });
    for f in fields.iter().chain(mapping.iter().flatten()) {
        if let Some(error) = f.error.lock().unwrap().take() {
            return Err(error);
        }
    }
    py.check_signals()?;
    let result = result.map_err(MeshingFailure::new_err)?;
    let out = PyDict::new(py);
    for (name, values) in [
        ("points", result.mesh.points),
        ("parameters", result.parameters),
    ] {
        out.set_item(
            name,
            Array2::from_shape_vec((values.len(), 3), values.into_iter().flatten().collect())
                .unwrap()
                .into_pyarray(py),
        )?;
    }
    out.set_item(
        "tetrahedra",
        Array2::from_shape_vec(
            (result.mesh.tets.len(), 4),
            result
                .mesh
                .tets
                .into_iter()
                .flatten()
                .map(|v| v as i64)
                .collect(),
        )
        .unwrap()
        .into_pyarray(py),
    )?;
    out.set_item(
        "surface",
        Array2::from_shape_vec(
            (result.mesh.surface.len(), 3),
            result
                .mesh
                .surface
                .into_iter()
                .flatten()
                .map(|v| v as i64)
                .collect(),
        )
        .unwrap()
        .into_pyarray(py),
    )?;
    out.set_item("constraint_masks", result.constraints.into_pyarray(py))?;
    let d = PyDict::new(py);
    d.set_item(
        "reverted_snap_vertices",
        result.quality.reverted_snap_vertices,
    )?;
    d.set_item("minimum_mmg_quality", result.quality.minimum_quality)?;
    d.set_item(
        "elements_below_quality_01",
        result.quality.elements_below_01,
    )?;
    d.set_item(
        "initial_minimum_mmg_quality",
        result.quality.initial_minimum_quality,
    )?;
    d.set_item(
        "initial_elements_below_quality_01",
        result.quality.initial_elements_below_01,
    )?;
    d.set_item("collapsed_vertices", result.quality.collapsed_vertices)?;
    d.set_item(
        "accepted_vertex_moves",
        result.quality.accepted_vertex_moves,
    )?;
    d.set_item(
        "accepted_reconnections",
        result.quality.accepted_reconnections,
    )?;
    d.set_item("seconds", start.elapsed().as_secs_f64())?;
    d.set_item("threads", 1)?;
    d.set_item(
        "callback_calls",
        fields
            .iter()
            .chain(mapping.iter().flatten())
            .map(|f| f.calls.load(Ordering::Relaxed))
            .sum::<usize>(),
    )?;
    out.set_item("diagnostics", d)?;
    Ok(out)
}
