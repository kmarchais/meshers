//! Full-face assemblies of axis-aligned boxes.
use super::*;
use serde::Deserialize;
use std::collections::BTreeMap;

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
struct Body {
    origin: Point,
    frame: [Point; 3],
    planes: [Vec<f64>; 3],
    tags: Vec<[u32; 6]>,
    cad_volume: f64,
}

// Align the subdivision and face diagonals even if imported local frames differ.
fn align(body: Body) -> Result<([[f64; 2]; 3], Value), String> {
    let mut bounds = [[0.; 2]; 3];
    let mut tags = [0; 6];
    let unsupported = "Expected axis-aligned CAD boxes";
    if body.tags.len() != 1 || body.planes.iter().any(|a| a.len() != 2) {
        return Err(unsupported.into());
    }
    for (i, d) in body.frame.iter().enumerate() {
        let axis = d.iter().position(|v| v.abs() == 1.).ok_or(unsupported)?;
        if d.iter().filter(|&&v| v != 0.).count() != 1 {
            return Err(unsupported.into());
        }
        for j in 0..2 {
            let k = if d[axis] > 0. { j } else { 1 - j };
            bounds[axis][k] = body.origin[axis] + body.planes[i][j] * d[axis];
            tags[2 * axis + k] = body.tags[0][2 * i + j];
        }
    }
    Ok((
        bounds,
        json!({"origin":[0,0,0],"frame":[[1,0,0],[0,1,0],[0,0,1]],"planes":bounds,
        "occupied":[[0,0,0]],"tags":[tags],"face_count":6,"cad_volume":body.cad_volume}),
    ))
}

fn contact(a: [[f64; 2]; 3], b: [[f64; 2]; 3]) -> Result<bool, String> {
    let span: [f64; 3] = std::array::from_fn(|i| a[i][1].min(b[i][1]) - a[i][0].max(b[i][0]));
    if span.iter().any(|&v| v < 0.) {
        return Ok(false);
    }
    if span.iter().all(|&v| v > 0.) {
        return Err("Overlapping assembly solids".into());
    }
    if (0..3).filter(|&k| a[k] == b[k]).count() != 2 {
        return Err("Expected full face contact between boxes".into());
    }
    Ok(true)
}

/// Mesh explicit box solids in transfer order. Global face IDs are
/// 6 * zero-based solid ID + one-based local CAD face ID.
pub fn generate_assembly(
    path: &Path,
    size: f64,
    max_tetrahedra: usize,
) -> Result<Assembly, String> {
    let mut options = Options {
        method: Method::Orthogonal,
        max_tetrahedra,
        ..Options::new(size)
    };
    options.validate()?;
    let bodies = Vec::<Body>::deserialize(native::read_method(path, &options, true)?.data)
        .map_err(|e| e.to_string())?;
    let mut result = Assembly::default();
    let mut ids = BTreeMap::new();
    let mut skin = BTreeMap::new();
    let mut boxes = Vec::new();
    let mut expected = std::collections::BTreeSet::new();
    for (i, body) in bodies.into_iter().enumerate() {
        let solid = u32::try_from(i).map_err(|_| "Too many solids")?;
        if solid >= u32::MAX / 6 {
            return Err("Too many CAD faces".into());
        }
        let (bounds, data) = align(body)?;
        for (j, &other) in boxes.iter().enumerate() {
            if contact(bounds, other)? {
                expected.insert([j as u32, solid]);
            }
        }
        boxes.push(bounds);
        let mesh = grid::generate(&data, &options)?;
        let (Cells::Tet4(tets), Surface::Tri3(faces)) = (mesh.cells, mesh.surface) else {
            return Err("Expected linear box mesh".into());
        };
        options.max_tetrahedra = options
            .max_tetrahedra
            .checked_sub(tets.len())
            .ok_or("Assembly exceeds max_tetrahedra")?;
        let map: Vec<_> = mesh
            .points
            .into_iter()
            .map(|p| {
                let key = p.map(|x| if x == 0. { 0 } else { x.to_bits() });
                *ids.entry(key).or_insert_with(|| {
                    result.points.push(p);
                    result.points.len() - 1
                })
            })
            .collect();
        for t in tets {
            result.tetrahedra.push(t.map(|v| map[v]));
            result.solid_ids.push(solid);
        }
        for (face, local) in faces.into_iter().zip(mesh.boundary_tags) {
            let face = face.map(|v| map[v]);
            let mut key = face;
            key.sort_unstable();
            let tag = 6 * solid + local;
            if let Some((other, old, old_tag)) = skin.remove(&key) {
                result.interfaces.push(old);
                result.interface_solids.push([other, solid]);
                result.interface_tags.push([old_tag, tag]);
                expected.remove(&[other, solid]);
            } else {
                skin.insert(key, (solid, face, tag));
            }
        }
    }
    if !expected.is_empty() {
        return Err("Unmatched assembly contact".into());
    }
    let internal: std::collections::BTreeSet<_> =
        result.interface_tags.iter().flatten().copied().collect();
    for (_, face, tag) in skin.into_values() {
        if internal.contains(&tag) {
            return Err("Incomplete assembly contact".into());
        }
        result.surface.push(face);
        result.boundary_tags.push(tag);
    }
    Ok(result)
}
