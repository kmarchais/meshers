//! Structured CAD grids and convex halfspace intersections.
mod hex;
mod orthogonal;

pub(crate) use orthogonal::generate_assembly as generate_orthogonal_assembly;

use crate::{Cells, Mesh, Method, Options, Surface, meshing_failed};
use meshers_core::{Point, cross, determinant, dot, implicit, norm, quadratic, quality, sub};
use serde::Deserialize;
use serde_json::{Value, json};

const LINEAR_MM: f64 = 1e-5;
type Index = [usize; 3];
// Local node order for a VTK Hex8.
const CORNERS: [Index; 8] = [
    [0, 0, 0],
    [1, 0, 0],
    [1, 1, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 0, 1],
    [1, 1, 1],
    [0, 1, 1],
];
// Each outward quad starts at its lowest structured index. Its 0-2 diagonal
// agrees with the Freudenthal split of the adjacent box.
const SIDES: [[usize; 4]; 6] = [
    [0, 4, 7, 3],
    [1, 2, 6, 5],
    [0, 1, 5, 4],
    [3, 7, 6, 2],
    [0, 3, 2, 1],
    [4, 5, 6, 7],
];
const TETS: [[usize; 4]; 6] = [
    [0, 1, 2, 6],
    [0, 5, 1, 6],
    [0, 2, 3, 6],
    [0, 3, 7, 6],
    [0, 4, 5, 6],
    [0, 7, 4, 6],
];

fn indices(shape: Index) -> impl Iterator<Item = Index> {
    (0..shape[0])
        .flat_map(move |i| (0..shape[1]).flat_map(move |j| (0..shape[2]).map(move |k| [i, j, k])))
}

fn linear([i, j, k]: Index, shape: Index) -> usize {
    (i * shape[1] + j) * shape[2] + k
}

fn count(ratio: f64, budget: usize, message: &str) -> Result<usize, String> {
    if !ratio.is_finite() || ratio > budget as f64 {
        return Err(message.into());
    }
    Ok((ratio.ceil() as usize).max(1))
}

fn checked_cells(shape: Index, budget: usize, message: &str) -> Result<usize, String> {
    let n = shape.into_iter().try_fold(1usize, usize::checked_mul);
    // Each box needs at most eight nodes, with three coordinates apiece.
    n.filter(|&n| n <= budget && n <= isize::MAX as usize / (8 * size_of::<Point>()))
        .ok_or_else(|| message.into())
}

fn straight_ratio(length: f64, size: f64) -> f64 {
    length / size - (1e-8 / size).min(1e-7)
}

fn face_names(n: usize) -> Vec<String> {
    (1..=n).map(|i| format!("face{i}")).collect()
}

fn corners_at(index: Index, id: impl Fn(Index) -> usize) -> [usize; 8] {
    CORNERS.map(|offset| id(std::array::from_fn(|a| index[a] + offset[a])))
}

#[derive(Default)]
struct Boundary {
    quads: Vec<[usize; 4]>,
    tags: Vec<u32>,
}

impl Boundary {
    fn append_side(
        &mut self,
        shape: Index,
        side: usize,
        tag: u32,
        reverse: bool,
        id: impl Fn(Index) -> usize,
    ) {
        if tag == 0 {
            return;
        }
        let axis = side / 2;
        let mut slab = shape;
        slab[axis] = 1;
        for mut index in indices(slab) {
            index[axis] = (side % 2) * (shape[axis] - 1);
            let block = corners_at(index, &id);
            let mut face = SIDES[side].map(|i| block[i]);
            if reverse {
                face.swap(1, 3);
            }
            self.quads.push(face);
            self.tags.push(tag);
        }
    }

    fn masks(&self, n: usize) -> Vec<u32> {
        let mut masks = vec![0; n];
        for (&q, &tag) in self.quads.iter().zip(&self.tags) {
            for node in q {
                masks[node] |= 1 << (tag - 1);
            }
        }
        masks
    }
}

fn append_tets(
    out: &mut Vec<[usize; 4]>,
    shape: Index,
    reverse: bool,
    id: impl Fn(Index) -> usize,
) {
    for mut pattern in TETS {
        if reverse {
            pattern.swap(1, 2);
        }
        for index in indices(shape) {
            let block = corners_at(index, &id);
            out.push(pattern.map(|i| block[i]));
        }
    }
}

fn split_grid(
    points: Vec<Point>,
    tets: Vec<[usize; 4]>,
    boundary: Boundary,
    nfaces: usize,
) -> Mesh {
    let masks = boundary.masks(points.len());
    let mut triangles = Vec::with_capacity(boundary.tags.len() * 2);
    let mut tags = Vec::with_capacity(boundary.tags.len() * 2);
    for ([a, b, c, d], tag) in boundary.quads.into_iter().zip(boundary.tags) {
        triangles.extend([[a, b, c], [a, c, d]]);
        tags.extend([tag, tag]);
    }
    Mesh {
        points,
        cells: Cells::Tet4(tets),
        surface: Surface::Tri3(triangles),
        boundary_tags: tags,
        constraint_masks: Some(masks),
        constraint_names: face_names(nfaces),
        diagnostics: Default::default(),
    }
}

fn tet_metrics(mesh: &mut Mesh) -> Result<(), String> {
    let Cells::Tet4(cells) = &mesh.cells else {
        return Err("Expected Tet4 cells".into());
    };
    let mut volume = 0.;
    let mut minimum = f64::INFINITY;
    for cell in cells {
        let points = cell.map(|i| mesh.points[i]);
        let det = determinant(points);
        if !det.is_finite() || det <= 0. {
            return Err("Grid produced a degenerate or inverted tetrahedron".into());
        }
        volume += det / 6.;
        minimum = minimum.min(quality(points));
    }
    mesh.diagnostics.insert("volume".into(), json!(volume));
    mesh.diagnostics
        .insert("minimum_mmg_quality".into(), json!(minimum.powf(1.5)));
    Ok(())
}

#[derive(Deserialize)]
struct Polyhedron {
    points: Vec<Point>,
    origins: Vec<Point>,
    normals: Vec<Point>,
    face_vertices: Vec<Vec<usize>>,
    cad_volume: f64,
}

fn clipped_fallback(solid: &Polyhedron, options: &Options, reason: &str) -> Result<Mesh, String> {
    if solid.origins.len() > implicit::intersection::MAX_CONSTRAINTS {
        return Err(meshing_failed(format!(
            "faceted: {reason}, too many planes for clipping"
        )));
    }
    let mut mesh = polyhedral(solid, options)?;
    mesh.diagnostics
        .insert("faceted_fallback".into(), json!(reason));
    Ok(mesh)
}

fn faceted(solid: &Polyhedron, options: &Options) -> Result<Mesh, String> {
    let mut surface = Vec::new();
    for (i, ids) in solid.face_vertices.iter().enumerate() {
        if ids.len() < 3 {
            return Err("invalid planar loop".into());
        }
        let center: Point = std::array::from_fn(|k| {
            ids.iter().map(|&v| solid.points[v][k]).sum::<f64>() / ids.len() as f64
        });
        let x = sub(solid.points[ids[0]], center);
        let y = cross(solid.normals[i], x);
        let angle = |v: usize| {
            let d = sub(solid.points[v], center);
            dot(d, y).atan2(dot(d, x))
        };
        let mut ring = ids.clone();
        ring.sort_by(|&a, &b| angle(a).total_cmp(&angle(b)));
        let anchor = ring.iter().position(|&v| v == ids[0]).unwrap();
        ring.rotate_left(anchor);
        // Longest-edge bisection cannot remove a short constrained edge.
        // Clip the planes directly before spending the recovery budget.
        if ring
            .iter()
            .zip(ring.iter().cycle().skip(1))
            .any(|(&a, &b)| norm(sub(solid.points[a], solid.points[b])) < options.size)
        {
            return clipped_fallback(solid, options, "short CAD edge");
        }
        for pair in ring[1..].windows(2) {
            surface.push(([ring[0], pair[0], pair[1]], i as u32 + 1));
        }
    }
    let mut result =
        crate::recovery::recover(solid.points.clone(), surface, options.max_tetrahedra, 64)
            .map_err(meshing_failed)?;
    // Tolerance-level nonplanarity in IGES can leave a near-flat Delaunay
    // cell between two possible diagonals of one planar face. Convexity was
    // checked on import, so the vertex mean can see every recovered facet.
    let fan = result
        .cells
        .iter()
        .any(|t| quality(t.map(|i| result.points[i])) < 1e-8);
    if fan {
        if result.facets.len() > options.max_tetrahedra {
            return Err(meshing_failed("fan exceeds max_tetrahedra"));
        }
        let apex = result.points.len();
        result.points.push(std::array::from_fn(|k| {
            solid.points.iter().map(|p| p[k]).sum::<f64>() / solid.points.len() as f64
        }));
        result.cells = result
            .facets
            .iter()
            .map(|&([a, b, c], _)| [apex, a, b, c])
            .collect();
    }
    crate::recovery::refine(&mut result, options.size, options.max_tetrahedra)
        .map_err(meshing_failed)?;
    // Recovery can also introduce slivers on otherwise well-spaced inputs.
    if result
        .cells
        .iter()
        .any(|t| quality(t.map(|i| result.points[i])).powf(1.5) < 0.01)
    {
        return clipped_fallback(solid, options, "minimum MMG below 0.01");
    }
    let mut masks = vec![0u32; result.points.len()];
    for &(f, tag) in &result.facets {
        for v in f {
            masks[v] |= 1 << (tag - 1);
        }
    }
    let (faces, tags) = result.facets.into_iter().unzip();
    let mut diagnostics = serde_json::Map::new();
    diagnostics.insert("recovery_fan".into(), json!(fan));
    diagnostics.insert(
        "initial_missing_facets".into(),
        json!(result.initial_missing),
    );
    diagnostics.insert("recovery_splits".into(), json!(result.split_count));
    Ok(Mesh {
        points: result.points,
        cells: Cells::Tet4(result.cells),
        surface: Surface::Tri3(faces),
        boundary_tags: tags,
        constraint_masks: Some(masks),
        constraint_names: face_names(solid.normals.len()),
        diagnostics,
    })
}

fn mapped(solid: &Polyhedron, options: &Options) -> Result<Mesh, String> {
    if solid.points.len() != 8
        || solid.face_vertices.len() != 6
        || solid.face_vertices.iter().any(|f| f.len() != 4)
    {
        return Err("Mapped grid requires six quadrilateral faces and eight corners".into());
    }
    let faces = &solid.face_vertices;
    let mut pairs = Vec::new();
    let mut used = [false; 6];
    for i in 0..6 {
        for j in i + 1..6 {
            if faces[i].iter().all(|v| !faces[j].contains(v)) {
                if used[i] || used[j] {
                    return Err("Expected three disjoint opposite face pairs".into());
                }
                pairs.push([i, j]);
                used[i] = true;
                used[j] = true;
            }
        }
    }
    if pairs.len() != 3 {
        return Err("Expected three disjoint opposite face pairs".into());
    }
    let mut corners = [[0.; 3]; 8];
    for (corner, sides) in corners.iter_mut().zip(CORNERS) {
        let incident = |v: &usize| (0..3).all(|a| faces[pairs[a][sides[a]]].contains(v));
        let mut shared = (0..8).filter(incident);
        *corner = solid.points[shared.next().ok_or("Missing mapped grid corner")?];
        if shared.next().is_some() {
            return Err("Expected a unique vertex at each mapped grid corner".into());
        }
    }
    let hex8 = matches!(options.method, Method::MappedHex8);
    let budget = options.max_tetrahedra / if hex8 { 1 } else { 6 };
    let message = "Mapped grid exceeds the cell budget";
    let mut shape = [0; 3];
    for axis in 0..3 {
        let mut length = 0.;
        for (i, mut c) in CORNERS
            .into_iter()
            .enumerate()
            .filter(|(_, c)| c[axis] == 0)
        {
            c[axis] = 1;
            let j = CORNERS.iter().position(|&x| x == c).unwrap();
            length += norm(sub(corners[i], corners[j]));
        }
        shape[axis] = count(length * 0.25 / options.size, budget, message)?;
    }
    checked_cells(shape, budget, message)?;
    let nodes = shape.map(|n| n + 1);
    let points: Vec<_> = indices(nodes)
        .map(|index| {
            let mut point = [0.; 3];
            for (local, corner) in CORNERS.iter().zip(corners) {
                let mut weight = 1.;
                for a in 0..3 {
                    let t = index[a] as f64 / shape[a] as f64;
                    weight *= if local[a] == 0 { 1. - t } else { t };
                }
                for d in 0..3 {
                    point[d] += weight * corner[d];
                }
            }
            point
        })
        .collect();
    let id = |i| linear(i, nodes);
    let block = corners_at([0; 3], id);
    let orientation = determinant([0, 1, 3, 4].map(|i| points[block[i]]));
    let reverse = orientation < 0.;
    let mut boundary = Boundary::default();
    for (side, face) in pairs.into_iter().flatten().enumerate() {
        boundary.append_side(shape, side, face as u32 + 1, reverse, id);
    }
    let mut mesh = if hex8 {
        let cells = indices(shape)
            .map(|index| {
                let cell = corners_at(index, id);
                if reverse {
                    [0, 3, 2, 1, 4, 7, 6, 5].map(|i| cell[i])
                } else {
                    cell
                }
            })
            .collect();
        hex::mesh(points, cells, boundary, 6)?
    } else {
        let mut tets = Vec::new();
        append_tets(&mut tets, shape, reverse, id);
        split_grid(points, tets, boundary, 6)
    };
    mesh.diagnostics.insert("grid_cells".into(), json!(shape));
    Ok(mesh)
}

fn polyhedral(solid: &Polyhedron, options: &Options) -> Result<Mesh, String> {
    let mut shape = [0; 3];
    let mut bounds = [[0.; 3]; 2];
    for a in 0..3 {
        let lo = solid
            .points
            .iter()
            .map(|p| p[a])
            .fold(f64::INFINITY, f64::min);
        let hi = solid
            .points
            .iter()
            .map(|p| p[a])
            .fold(f64::NEG_INFINITY, f64::max);
        let width = hi - lo;
        let ratio = width / options.size;
        if ratio > 127. {
            return Err(
                "Polyhedral background grid exceeds its 128-interval per-axis budget".into(),
            );
        }
        shape[a] = ((ratio.ceil() as usize) + 1).max(4);
        let pad = width.min(options.size) / 2.;
        bounds[0][a] = lo - pad;
        bounds[1][a] = hi + pad;
    }
    checked_cells(
        shape,
        options.max_tetrahedra / 12,
        "Polyhedral background grid exceeds the tetrahedron budget",
    )?;
    let preparation = std::time::Instant::now();
    let fields: Vec<_> = solid
        .origins
        .iter()
        .zip(&solid.normals)
        .map(|(&o, &n)| move |p| dot(sub(p, o), n))
        .collect();
    let refs: Vec<_> = fields
        .iter()
        .map(|f| f as &dyn implicit::ScalarField)
        .collect();
    let start = std::time::Instant::now();
    let cut = implicit::intersection::generate(
        &refs,
        |p| p,
        implicit::Options {
            bounds,
            cells: shape,
            geometry_tolerance: 0.,
            max_tetrahedra: options.max_tetrahedra,
            ..Default::default()
        },
    )
    .map_err(meshing_failed)?;
    let seconds = start.elapsed().as_secs_f64();
    // The core mask is u16 by default and u32 in wide-constraints builds.
    #[allow(clippy::useless_conversion)]
    let masks: Vec<_> = cut.constraints.into_iter().map(u32::from).collect();
    let tags = cut
        .mesh
        .surface
        .iter()
        .map(|tri| {
            let mask = tri.iter().fold(u32::MAX, |m, &v| m & masks[v]);
            if mask.count_ones() != 1 {
                return Err("Each surface triangle must belong to one CAD face");
            }
            Ok(mask.trailing_zeros() + 1)
        })
        .collect::<Result<Vec<_>, _>>()
        .map_err(meshing_failed)?;
    let quality = cut.quality;
    let diagnostics = json!({
        "reverted_snap_vertices":quality.reverted_snap_vertices,
        "initial_minimum_mmg_quality":quality.initial_minimum_quality,
        "initial_elements_below_quality_01":quality.initial_elements_below_01,
        "elements_below_quality_01":quality.elements_below_01,
        "collapsed_vertices":quality.collapsed_vertices,
        "accepted_vertex_moves":quality.accepted_vertex_moves,
        "accepted_reconnections":quality.accepted_reconnections,
        "background_cells":shape, "seconds": seconds, "threads":1, "callback_calls":0,
        "preparation_seconds": (start-preparation).as_secs_f64(),
        "evaluator":"native","empty":cut.mesh.tets.is_empty(),"sampled_surface_error":null,
    });
    Ok(Mesh {
        points: cut.mesh.points,
        cells: Cells::Tet4(cut.mesh.tets),
        surface: Surface::Tri3(cut.mesh.surface),
        constraint_names: face_names(refs.len()),
        boundary_tags: tags,
        constraint_masks: Some(masks),
        diagnostics: diagnostics.as_object().unwrap().clone(),
    })
}

fn check_boundary<const N: usize>(
    mesh: &Mesh,
    faces: &[[usize; N]],
    solid: &Polyhedron,
) -> Result<(), String> {
    let masks = mesh
        .constraint_masks
        .as_ref()
        .ok_or("Missing CAD face masks")?;
    let mut found = vec![false; solid.normals.len()];
    for (face, &tag) in faces.iter().zip(&mesh.boundary_tags) {
        let index = (tag - 1) as usize;
        let n = *solid.normals.get(index).ok_or("Invalid CAD face tag")?;
        found[index] = true;
        let p = face.map(|v| mesh.points[v]);
        let mask = face.iter().fold(u32::MAX, |m, &v| m & masks[v]);
        if mask != 1 << index
            || dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), n) <= 0.
            || p.iter()
                .any(|&v| dot(sub(v, solid.origins[index]), n).abs() > LINEAR_MM)
        {
            return Err("Surface faces do not match their oriented CAD planes".into());
        }
    }
    if found.contains(&false) {
        return Err("Missing CAD boundary face".into());
    }
    for (&p, &mask) in mesh.points.iter().zip(masks) {
        if mask != 0
            && solid
                .origins
                .iter()
                .zip(&solid.normals)
                .any(|(&o, &n)| dot(sub(p, o), n) > LINEAR_MM)
        {
            return Err("Surface vertices extend outside the convex CAD solid".into());
        }
    }
    Ok(())
}

fn elevate(mesh: &mut Mesh) -> Result<(), String> {
    let (Cells::Tet4(cells), Surface::Tri3(faces)) = (&mesh.cells, &mesh.surface) else {
        return Err("Expected Tet4 mesh".into());
    };
    let masks = mesh
        .constraint_masks
        .as_mut()
        .ok_or("Missing parent face masks")?;
    let (ends, tets, triangles) = quadratic::edge_nodes(mesh.points.len(), cells, faces)?;
    for [a, b] in ends {
        mesh.points.push(std::array::from_fn(|d| {
            (mesh.points[a][d] + mesh.points[b][d]) / 2.
        }));
        masks.push(masks[a] & masks[b]);
    }
    let mut volume = 0.;
    for tet in &tets {
        let v = quadratic::signed_volume(&tet.map(|i| mesh.points[i]));
        if !v.is_finite() || v <= 0. {
            return Err("Invalid quadratic volume in CAD grid".into());
        }
        volume += v;
    }
    mesh.cells = Cells::Tet10(tets);
    mesh.surface = Surface::Tri6(triangles);
    let linear = mesh
        .diagnostics
        .insert("volume".into(), json!(volume))
        .unwrap();
    mesh.diagnostics.insert("linear_volume".into(), linear);
    Ok(())
}

pub(crate) fn generate(data: &Value, options: &Options) -> Result<Mesh, String> {
    if matches!(options.method, Method::AnnularHex8) {
        return hex::annular(data, options);
    }
    let start = std::time::Instant::now();
    let (mut mesh, cad_volume) = if matches!(options.method, Method::Orthogonal) {
        orthogonal::generate(data, options)?
    } else {
        let solid = Polyhedron::deserialize(data).map_err(|e| e.to_string())?;
        let limit = implicit::intersection::MAX_CONSTRAINTS;
        if options.method != Method::Faceted && solid.origins.len() > limit {
            return Err(format!(
                "This build accepts at most {limit} polyhedral CAD faces"
            ));
        }
        let mut mesh = match options.method {
            Method::Mapped | Method::MappedHex8 => mapped(&solid, options)?,
            Method::Faceted => faceted(&solid, options)?,
            Method::Polyhedral => polyhedral(&solid, options)?,
            _ => return Err("Expected planar grid method".into()),
        };
        match &mesh.surface {
            Surface::Tri3(f) => check_boundary(&mesh, f, &solid),
            Surface::Quad4(f) => check_boundary(&mesh, f, &solid),
            _ => Err("Expected linear surface".into()),
        }
        .map_err(meshing_failed)?;
        mesh.diagnostics
            .insert("polyhedral_constraints".into(), json!(solid.normals.len()));
        (mesh, solid.cad_volume)
    };
    if matches!(mesh.cells, Cells::Tet4(_)) {
        tet_metrics(&mut mesh).map_err(meshing_failed)?;
        if options.method == Method::Polyhedral || mesh.diagnostics.contains_key("faceted_fallback")
        {
            mesh.diagnostics.insert(
                "workflow_seconds".into(),
                json!(start.elapsed().as_secs_f64()),
            );
        }
        if options.order == 2 {
            elevate(&mut mesh).map_err(meshing_failed)?;
        }
    }
    let volume = mesh.diagnostics["volume"]
        .as_f64()
        .ok_or_else(|| meshing_failed("Nonfinite mesh volume"))?;
    if (volume - cad_volume).abs() > 1e-7 * cad_volume {
        return Err(meshing_failed(
            "Signed mesh volume disagrees with the CAD solid",
        ));
    }
    mesh.diagnostics
        .insert("cad_volume".into(), json!(cad_volume));
    Ok(mesh)
}
