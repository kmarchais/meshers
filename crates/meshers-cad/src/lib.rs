//! Read a single STEP or IGES solid in millimetres and mesh its tagged boundary.
//! Open CASCADE handles CAD exchange. Native generation requires no Python runtime.
//!
//! ```no_run
//! use meshers_cad::{Cells, Method, Options, generate};
//! use std::path::Path;
//!
//! let options = Options { method: Method::Annular, order: 2, ..Options::new(0.5) };
//! let mesh = generate(Path::new("tube.step"), &options)?;
//! if let Cells::Tet10(tets) = mesh.cells {
//!     println!("{} quadratic tetrahedra", tets.len());
//! }
//! # Ok::<(), String>(())
//! ```
mod grid;
#[allow(unsafe_code)] // OCCT calls are isolated in this module.
mod native;
mod sweep;

use meshers_core::Point;
use serde_json::{Map, Value, json};
use std::{path::Path, str::FromStr, time::Instant};

/// Native meshing routes. Each route accepts a specific family of CAD solids.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Method {
    #[default]
    Prism,
    GradedPrism,
    LatticePrism,
    Annular,
    AnnularHex8,
    Revolution,
    Polyhedral,
    Mapped,
    MappedHex8,
    Orthogonal,
}

impl AsRef<str> for Method {
    fn as_ref(&self) -> &str {
        match self {
            Self::Prism => "prism",
            Self::GradedPrism => "graded-prism",
            Self::LatticePrism => "lattice-prism",
            Self::Annular => "annular",
            Self::AnnularHex8 => "annular-hex8",
            Self::Revolution => "revolution",
            Self::Polyhedral => "polyhedral",
            Self::Mapped => "mapped",
            Self::MappedHex8 => "mapped-hex8",
            Self::Orthogonal => "orthogonal",
        }
    }
}

impl FromStr for Method {
    type Err = String;
    fn from_str(name: &str) -> Result<Self, String> {
        [
            Self::Prism,
            Self::GradedPrism,
            Self::LatticePrism,
            Self::Annular,
            Self::AnnularHex8,
            Self::Revolution,
            Self::Polyhedral,
            Self::Mapped,
            Self::MappedHex8,
            Self::Orthogonal,
        ]
        .into_iter()
        .find(|m| m.as_ref() == name)
        .ok_or_else(|| format!("Unsupported CAD method: {name}"))
    }
}

/// All lengths are in millimetres. The cell budget also applies to Hex8 grids.
#[derive(Clone, Debug)]
pub struct Options {
    pub size: f64,
    pub method: Method,
    pub max_tetrahedra: usize,
    pub order: usize,
    pub chord_tolerance: Option<f64>,
    pub axial_layers: Option<usize>,
    pub rim_growth: Option<f64>,
    pub reentrant_sizing: Option<(f64, f64)>,
}

impl Options {
    /// Set the target edge spacing and use first-order prism meshing by default.
    pub fn new(size: f64) -> Self {
        Self {
            size,
            method: Method::Prism,
            max_tetrahedra: 2_000_000,
            order: 1,
            chord_tolerance: None,
            axial_layers: None,
            rim_growth: None,
            reentrant_sizing: None,
        }
    }

    fn validate(&self) -> Result<(), String> {
        let positive = |v: f64| v.is_finite() && v > 0.;
        if !positive(self.size) {
            return Err("size must be finite and positive".into());
        }
        if self.max_tetrahedra == 0 || self.max_tetrahedra > isize::MAX as usize {
            return Err("max_tetrahedra must be a positive platform-sized integer".into());
        }
        if !matches!(self.order, 1 | 2) {
            return Err("CAD order must be 1 or 2".into());
        }
        if self.order == 2
            && matches!(
                self.method,
                Method::AnnularHex8
                    | Method::MappedHex8
                    | Method::Orthogonal
                    | Method::LatticePrism
            )
        {
            return Err(format!("{} requires order=1", self.method.as_ref()));
        }
        if self.chord_tolerance.is_some_and(|s| !positive(s)) {
            return Err("chord_tolerance must be finite and positive".into());
        }
        if self.chord_tolerance.is_some() && self.method == Method::Orthogonal {
            return Err("orthogonal does not support chord_tolerance".into());
        }
        if let Some(layers) = self.axial_layers {
            if self.method != Method::Prism {
                return Err("axial_layers requires method='prism'".into());
            }
            if layers == 0 {
                return Err("axial_layers must be positive".into());
            }
        }
        if let Some(growth) = self.rim_growth
            && (self.method != Method::LatticePrism || !positive(growth))
        {
            return Err("rim_growth requires lattice-prism and finite positive growth".into());
        }
        if let Some((tip, growth)) = self.reentrant_sizing
            && (self.method != Method::Prism
                || !positive(tip)
                || tip > self.size
                || !positive(growth))
        {
            return Err(
                "reentrant_sizing requires a prism, 0 < tip <= size and finite positive growth"
                    .into(),
            );
        }
        Ok(())
    }
}

impl Default for Options {
    fn default() -> Self {
        Self::new(1.)
    }
}

/// Cell connectivity in VTK node order.
#[derive(Debug)]
pub enum Cells {
    Tet4(Vec<[usize; 4]>),
    Tet10(Vec<[usize; 10]>),
    Hex8(Vec<[usize; 8]>),
}

/// Outward-oriented facets, with the same point IDs as the volume.
#[derive(Debug)]
pub enum Surface {
    Tri3(Vec<[usize; 3]>),
    Tri6(Vec<[usize; 6]>),
    Quad4(Vec<[usize; 4]>),
}

#[derive(Debug)]
pub struct Mesh {
    pub points: Vec<Point>,
    pub cells: Cells,
    pub surface: Surface,
    /// One-based imported CAD face ID for each boundary facet.
    pub boundary_tags: Vec<u32>,
    pub constraint_masks: Option<Vec<u32>>,
    pub constraint_names: Vec<String>,
    pub diagnostics: Map<String, Value>,
}

// The Python binding distinguishes an invalid input from a failed mesh.
fn meshing_failed(error: impl std::fmt::Display) -> String {
    format!("meshing failed: {error}")
}

/// Mesh a single STEP or IGES solid, preserving its original CAD face tags.
///
/// # Errors
/// Reports invalid options, unsupported topology, file and budget failures.
pub fn generate(path: &Path, options: &Options) -> Result<Mesh, String> {
    options.validate()?;
    let start = Instant::now();
    let input = native::read(path, options, None)?;
    let imported = Instant::now();
    let planar = matches!(
        options.method,
        Method::Orthogonal | Method::Mapped | Method::MappedHex8 | Method::Polyhedral
    );
    let mut mesh = if planar || options.method == Method::AnnularHex8 {
        grid::generate(&input.data, options)?
    } else {
        sweep::generate(input.data, options)?
    };
    let timer = if planar {
        "cad_import_seconds"
    } else {
        "cad_profile_seconds"
    };
    mesh.diagnostics
        .insert(timer.into(), json!((imported - start).as_secs_f64()));
    mesh.diagnostics.insert(
        "native_mesh_seconds".into(),
        json!(imported.elapsed().as_secs_f64()),
    );
    mesh.diagnostics.insert(
        "backend".into(),
        json!(format!("cad-{}", options.method.as_ref())),
    );
    if !planar {
        mesh.diagnostics
            .insert("chord_tolerance_mm".into(), json!(options.chord_tolerance));
    }
    if let Some(repair) = input.repair {
        mesh.diagnostics.insert("repair".into(), repair);
    }
    Ok(mesh)
}

/// Write a normalized BRep to a new file for Gmsh and return signed volume and face signatures.
/// Each signature holds area, centre of mass, and the six bounding-box coordinates.
///
/// # Errors
/// Returns exchange or file I/O errors if the solid cannot be preserved.
pub fn gmsh_reference(path: &Path, brep: &Path) -> Result<(f64, Vec<[f64; 10]>), String> {
    // Reserve the destination so an existing exchange file (including a link to
    // the input) cannot be truncated by the OCCT writer.
    std::fs::File::create_new(brep).map_err(|e| format!("CAD I/O: {}: {e}", brep.display()))?;
    let imported = native::read(path, &Options::default(), Some(brep)).inspect_err(|_| {
        let _ = std::fs::remove_file(brep);
    })?;
    serde_json::from_value(imported.data).map_err(|e| e.to_string())
}
