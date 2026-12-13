//! Triangle surfaces of CAD solids, with the edges between faces kept sharp.
use crate::{Method, Options, Surface, meshing_failed};
use meshers_core::Point;
use meshers_core::patch_remesh::{self, PatchSurface};
use serde_json::{Map, Value, json};
use std::{path::Path, time::Instant};

/// Ratio of the tessellation chord to the tolerance. The remesher measures its
/// error against the tessellation, so the tessellation's own error is kept well
/// under the tolerance.
const TESSELLATION_SHARE: f64 = 0.2;
/// Triangles per square of the target edge on a flat face (equilateral: 4 / sqrt(3)).
const TRIANGLES_PER_SQUARE: f64 = 2.309_401_076_758_503;

/// All lengths are in millimetres.
#[derive(Clone, Debug)]
pub struct SurfaceOptions {
    /// Longest target edge, used on flat faces. Must be finite and positive.
    pub size: f64,
    /// Largest sampled distance between the result and the tessellation of the
    /// solid. Edges shorten on curved faces until it holds. `None`: 5 % of `size`.
    pub tolerance: Option<f64>,
    /// Shortest target edge. `None`: `size / 20`.
    pub min_size: Option<f64>,
    /// Largest growth of the target edge per unit distance. Defaults to 0.3.
    pub gradation: f64,
    /// Remeshing passes. Defaults to 10.
    pub iterations: usize,
    /// Angle in degrees between the normals of two triangles of one face above
    /// which their edge is also kept sharp. Defaults to 0: only the edges between
    /// faces.
    pub feature_angle: f64,
    /// Largest number of triangles, estimated before remeshing and checked after.
    /// Defaults to 2,000,000.
    pub max_triangles: usize,
}

impl SurfaceOptions {
    /// Target edge `size` millimetres with the default controls.
    #[must_use]
    pub fn new(size: f64) -> Self {
        Self {
            size,
            tolerance: None,
            min_size: None,
            gradation: 0.3,
            iterations: 10,
            feature_angle: 0.,
            max_triangles: 2_000_000,
        }
    }

    fn tolerance(&self) -> f64 {
        self.tolerance.unwrap_or(0.05 * self.size)
    }

    fn validate(&self) -> Result<(), String> {
        let positive = |v: f64| v.is_finite() && v > 0.;
        if !positive(self.size) {
            return Err("size must be finite and positive".into());
        }
        if !positive(self.tolerance()) {
            return Err("tolerance must be finite and positive".into());
        }
        if self.min_size.is_some_and(|m| !positive(m) || m > self.size) {
            return Err("min_size must be finite, positive and at most size".into());
        }
        if !(self.gradation.is_finite() && self.gradation >= 0.) {
            return Err("gradation must be finite and non-negative".into());
        }
        if !(0. ..180.).contains(&self.feature_angle) {
            return Err("feature_angle must be in [0, 180) degrees".into());
        }
        if self.max_triangles == 0 {
            return Err("max_triangles must be positive".into());
        }
        Ok(())
    }
}

/// A closed, outward triangle surface of a CAD solid.
#[derive(Debug)]
pub struct SurfaceMesh {
    /// Coordinates in millimetres.
    pub points: Vec<Point>,
    /// Counter-clockwise seen from outside.
    pub triangles: Vec<[usize; 3]>,
    /// One-based CAD face ID of each triangle, in the file's face order.
    pub face_tags: Vec<u32>,
    /// Tessellation and remeshing measurements, including the sampled errors and
    /// the signed volume in cubic millimetres.
    pub diagnostics: Map<String, Value>,
}

// Keep the kernel at the CAD exchange boundary. The prism route needs just
// one layer to expose its two caps and ruled sides to the surface remesher.
fn seed(path: &Path, size: f64, chord: f64) -> Result<(PatchSurface, Method, Value), String> {
    let mut errors = Vec::new();
    for method in [
        Method::Prism,
        Method::Annular,
        Method::Revolution,
        Method::Orthogonal,
        Method::Polyhedral,
    ] {
        let options = Options {
            method,
            axial_layers: (method == Method::Prism).then_some(1),
            chord_tolerance: matches!(method, Method::Prism | Method::Annular | Method::Revolution)
                .then_some(chord),
            ..Options::new(size)
        };
        match seed_for_method(path, &options) {
            Ok(seed) => return Ok(seed),
            Err(e) if e.starts_with("CAD I/O") => return Err(e),
            Err(e) => errors.push(format!("{}: {e}", method.as_ref())),
        }
    }
    Err(meshing_failed(errors.join("; ")))
}

fn seed_for_method(
    path: &Path,
    options: &Options,
) -> Result<(PatchSurface, Method, Value), String> {
    if options.method == Method::Annular {
        options.validate()?;
        let input = crate::native::read(path, options)?;
        let section = serde_json::from_value(input.data).map_err(|e| e.to_string())?;
        let skin =
            meshers_core::cad::annulus_surface(section, options.size, options.max_tetrahedra)?;
        return Ok((skin, options.method, input.repair.unwrap_or(Value::Null)));
    }
    let mesh = crate::generate(path, options)?;
    let Surface::Tri3(mut triangles) = mesh.surface else {
        return Err(meshing_failed("expected a triangular CAD boundary"));
    };
    let mut points = Vec::new();
    let mut ids = vec![usize::MAX; mesh.points.len()];
    for i in triangles.iter_mut().flatten() {
        if ids[*i] == usize::MAX {
            ids[*i] = points.len();
            points.push(mesh.points[*i]);
        }
        *i = ids[*i];
    }
    let repair = mesh
        .diagnostics
        .get("repair")
        .cloned()
        .unwrap_or(Value::Null);
    Ok((
        PatchSurface {
            points,
            triangles,
            patches: mesh.boundary_tags,
        },
        options.method,
        repair,
    ))
}

/// Mesh the boundary of a single STEP or IGES solid with triangles, keeping the
/// edges between its faces.
///
/// Remesh the tagged skin of a native prism, annular, revolution, orthogonal
/// or convex polyhedral construction. Distances are sampled against that skin.
/// Unsupported solids return a meshing error.
///
///
/// # Errors
/// Reports invalid options, unreadable or invalid solids, tessellation failures,
/// a result over the triangle budget and a remeshing result outside the tolerance.
pub fn generate_surface(path: &Path, options: &SurfaceOptions) -> Result<SurfaceMesh, String> {
    options.validate()?;
    let start = Instant::now();
    let tolerance = options.tolerance();
    let chord = TESSELLATION_SHARE * tolerance;
    let (input, method, repair) = seed(path, options.size, chord)?;
    let imported = Instant::now();

    let area: f64 = input
        .triangles
        .iter()
        .map(|t| triangle_area(t.map(|i| input.points[i])))
        .sum();
    let estimate = TRIANGLES_PER_SQUARE * area / (options.size * options.size);
    if estimate > options.max_triangles as f64 {
        return Err(meshing_failed(format!(
            "about {estimate:.0} triangles at size {} exceed max_triangles {}",
            options.size, options.max_triangles
        )));
    }
    let tessellation_triangles = input.triangles.len();
    let faces = input
        .patches
        .iter()
        .copied()
        .collect::<std::collections::BTreeSet<_>>()
        .len();
    let surface = input;
    let remesh = patch_remesh::Options {
        max_length: options.size,
        min_length: options.min_size.unwrap_or(options.size / 20.),
        tolerance,
        gradation: options.gradation,
        iterations: options.iterations,
        feature_angle: options.feature_angle,
    };
    let (result, report) = patch_remesh::remesh(&surface, &remesh).map_err(meshing_failed)?;
    if result.triangles.len() > options.max_triangles {
        return Err(meshing_failed(format!(
            "{} triangles exceed max_triangles {}",
            result.triangles.len(),
            options.max_triangles
        )));
    }

    let mut diagnostics = Map::new();
    let mut put = |key: &str, value: Value| diagnostics.insert(key.into(), value);
    put("backend", json!("cad-surface"));
    put("faces", json!(faces));
    put("seed_method", json!(method.as_ref()));
    put("tolerance_mm", json!(tolerance));
    put("tessellation_triangles", json!(tessellation_triangles));
    put("seed_seconds", json!((imported - start).as_secs_f64()));
    put(
        "native_mesh_seconds",
        json!(imported.elapsed().as_secs_f64()),
    );
    put("corners", json!(report.corners));
    put("feature_edges", json!(report.feature_edges));
    put("minimum_quality", json!(report.minimum_quality));
    put("maximum_surface_error_mm", json!(report.maximum_error));
    put(
        "maximum_coverage_error_mm",
        json!(report.maximum_coverage_error),
    );
    put("volume", json!(report.volume));
    if !repair.is_null() {
        put("repair", repair);
    }
    Ok(SurfaceMesh {
        points: result.points,
        triangles: result.triangles,
        face_tags: result.patches,
        diagnostics,
    })
}

fn triangle_area([a, b, c]: [Point; 3]) -> f64 {
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    0.5 * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
}

#[cfg(all(test, not(feature = "wheel-bridge")))]
#[test]
fn annular_seed_keeps_imported_face_ids_and_winding() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../benchmarks/cad/fixtures");
    let options = Options {
        method: Method::Annular,
        chord_tolerance: Some(0.01),
        ..Options::new(0.5)
    };
    for file in ["tube.step", "tube.iges"] {
        let path = dir.join(file);
        let (skin, _, _) = seed_for_method(&path, &options).unwrap();
        let volume = crate::generate(&path, &options).unwrap();
        assert_eq!(skin.patches, volume.boundary_tags);
        let Surface::Tri3(faces) = volume.surface else {
            panic!("expected triangles")
        };
        assert_eq!(skin.triangles.len(), faces.len());
        for (tri, face) in skin.triangles.iter().zip(faces) {
            assert_eq!(tri.map(|i| skin.points[i]), face.map(|i| volume.points[i]));
        }
    }
}
