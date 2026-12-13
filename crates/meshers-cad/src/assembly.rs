//! Conforming multi-solid CAD assemblies (orthogonal and shared-axis prisms).
use super::*;
use meshers_core::cad::{PrismProfile, mesh_prism_assembly};
use serde::Deserialize;

#[derive(Default)]
pub struct Assembly {
    pub points: Vec<Point>,
    pub tetrahedra: Vec<[usize; 4]>,
    pub solid_ids: Vec<u32>,
    pub surface: Vec<[usize; 3]>,
    pub boundary_tags: Vec<u32>,
    pub interfaces: Vec<[usize; 3]>,
    pub interface_solids: Vec<[u32; 2]>,
    pub interface_tags: Vec<[u32; 2]>,
}

#[derive(Deserialize)]
struct PrismAssemblyData {
    face_counts: Vec<usize>,
    bodies: Vec<PrismProfile>,
}

/// Mesh explicit multi-solid STEP/IGES assemblies in transfer order.
///
/// Supports:
/// - Orthogonal assemblies sharing three perpendicular face directions
///   (arbitrary 3D rotation, stepped/L-shaped solids, nested cavities,
///   full or partial face contacts, edge/corner contacts, or separation).
/// - Right-prism assemblies sharing a common sweep axis (planar or cylindrical
///   walls, fiber-in-matrix inclusions, stacked or side-by-side prisms).
///
/// Global face tags offset each solid's one-based local CAD face ID by the
/// cumulative face count of preceding solids (for 6-face boxes, `6 * solid_id + local`).
pub fn generate_assembly(
    path: &Path,
    size: f64,
    max_tetrahedra: usize,
) -> Result<Assembly, String> {
    let options = Options {
        method: Method::Orthogonal,
        max_tetrahedra,
        ..Options::new(size)
    };
    options.validate()?;
    let data = native::read_method(path, &options, true)?.data;
    match data.get("kind").and_then(Value::as_str) {
        Some("orthogonal") => grid::generate_orthogonal_assembly(&data, &options),
        Some("prism") => {
            let parsed = PrismAssemblyData::deserialize(data).map_err(|e| e.to_string())?;
            let m = mesh_prism_assembly(parsed.bodies, &parsed.face_counts, size, max_tetrahedra)?;
            Ok(Assembly {
                points: m.points,
                tetrahedra: m.tetrahedra,
                solid_ids: m.solid_ids,
                surface: m.surface,
                boundary_tags: m.boundary_tags,
                interfaces: m.interfaces,
                interface_solids: m.interface_solids,
                interface_tags: m.interface_tags,
            })
        }
        _ => Err("Unsupported multi-solid CAD assembly".into()),
    }
}
