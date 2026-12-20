use super::*;
use std::collections::BTreeMap;

#[derive(Deserialize)]
struct Orthogonal {
    origin: Point,
    frame: [Point; 3],
    planes: [Vec<f64>; 3],
    occupied: Vec<Index>,
    tags: Vec<[u32; 6]>,
    face_count: usize,
    cad_volume: f64,
}

pub(super) fn generate(data: &Value, options: &Options) -> Result<(Mesh, f64), String> {
    let grid = Orthogonal::deserialize(data).map_err(|e| e.to_string())?;
    let limit = options.max_tetrahedra / 6;
    let message = "Orthogonal grid exceeds max_tetrahedra";
    let mut offsets: [Vec<usize>; 3] = Default::default();
    for (offset, line) in offsets.iter_mut().zip(&grid.planes) {
        let mut total = 0usize;
        offset.push(total);
        for span in line.windows(2) {
            let n = count(
                straight_ratio(span[1] - span[0], options.size),
                limit,
                message,
            )?;
            total = total.checked_add(n).ok_or(message)?;
            offset.push(total);
        }
    }
    let extent =
        |index: Index| std::array::from_fn(|a| offsets[a][index[a] + 1] - offsets[a][index[a]]);
    let mut boxes = 0;
    for &index in &grid.occupied {
        boxes += checked_cells(extent(index), limit - boxes, message)?;
    }

    let mut coords: [Vec<f64>; 3] = Default::default();
    for a in 0..3 {
        for (span, interval) in grid.planes[a].windows(2).zip(offsets[a].windows(2)) {
            let n = interval[1] - interval[0];
            coords[a].extend((0..n).map(|i| span[0] + (span[1] - span[0]) * (i as f64 / n as f64)));
        }
        coords[a].push(*grid.planes[a].last().ok_or("Missing coordinate planes")?);
    }

    // Only occupied boxes contribute nodes. Sorted structured indices reproduce
    // the global Cartesian numbering even when there are internal cavities.
    let key =
        |block: Index, i: Index| -> Index { std::array::from_fn(|a| offsets[a][block[a]] + i[a]) };
    let mut ids = BTreeMap::new();
    for &block in &grid.occupied {
        for i in indices(extent(block).map(|n| n + 1)) {
            ids.insert(key(block, i), 0);
        }
    }
    let mut points = Vec::with_capacity(ids.len());
    for (index, id) in &mut ids {
        *id = points.len();
        points.push(std::array::from_fn(|d| {
            grid.origin[d]
                + (0..3)
                    .map(|a| coords[a][index[a]] * grid.frame[a][d])
                    .sum::<f64>()
        }));
    }
    let mut tets = Vec::with_capacity(boxes * 6);
    let mut boundary = Boundary::default();
    for (&block, tags) in grid.occupied.iter().zip(&grid.tags) {
        let shape = extent(block);
        let nodes = shape.map(|n| n + 1);
        let local: Vec<_> = indices(nodes).map(|i| ids[&key(block, i)]).collect();
        let id = |i| local[linear(i, nodes)];
        append_tets(&mut tets, shape, false, id);
        for (side, &tag) in tags.iter().enumerate() {
            boundary.append_side(shape, side, tag, false, id);
        }
    }
    let mut mesh = split_grid(points, tets, boundary, grid.face_count);
    mesh.diagnostics
        .insert("occupied_macro_boxes".into(), json!(grid.occupied.len()));
    Ok((mesh, grid.cad_volume))
}

#[derive(Deserialize)]
struct OrthogonalAssembly {
    origin: Point,
    frame: [Point; 3],
    planes: [Vec<f64>; 3],
    face_counts: Vec<usize>,
    occupied: Vec<Index>,
    owners: Vec<usize>,
    tags: Vec<[u32; 6]>,
}

pub(crate) fn generate_assembly(
    data: &Value,
    options: &Options,
) -> Result<crate::Assembly, String> {
    let grid = OrthogonalAssembly::deserialize(data).map_err(|e| e.to_string())?;
    let mut face_offsets = Vec::with_capacity(grid.face_counts.len());
    let mut total_faces = 0u32;
    for &c in &grid.face_counts {
        face_offsets.push(total_faces);
        let c32 = u32::try_from(c).map_err(|_| "Too many CAD faces")?;
        total_faces = total_faces.checked_add(c32).ok_or("Too many CAD faces")?;
    }
    let limit = options.max_tetrahedra / 6;
    let message = "Assembly exceeds max_tetrahedra";
    let mut offsets: [Vec<usize>; 3] = Default::default();
    for (offset, line) in offsets.iter_mut().zip(&grid.planes) {
        let mut total = 0usize;
        offset.push(total);
        for span in line.windows(2) {
            let n = count(
                straight_ratio(span[1] - span[0], options.size),
                limit,
                message,
            )?;
            total = total.checked_add(n).ok_or(message)?;
            offset.push(total);
        }
    }
    let extent =
        |index: Index| std::array::from_fn(|a| offsets[a][index[a] + 1] - offsets[a][index[a]]);
    let mut boxes = 0;
    for &index in &grid.occupied {
        boxes += checked_cells(extent(index), limit - boxes, message)?;
    }

    let mut coords: [Vec<f64>; 3] = Default::default();
    for a in 0..3 {
        for (span, interval) in grid.planes[a].windows(2).zip(offsets[a].windows(2)) {
            let n = interval[1] - interval[0];
            coords[a].extend((0..n).map(|i| span[0] + (span[1] - span[0]) * (i as f64 / n as f64)));
        }
        coords[a].push(*grid.planes[a].last().ok_or("Missing coordinate planes")?);
    }

    let key =
        |block: Index, i: Index| -> Index { std::array::from_fn(|a| offsets[a][block[a]] + i[a]) };
    let mut ids = BTreeMap::new();
    for &block in &grid.occupied {
        for i in indices(extent(block).map(|n| n + 1)) {
            ids.insert(key(block, i), 0);
        }
    }
    let mut points = Vec::with_capacity(ids.len());
    for (index, id) in &mut ids {
        *id = points.len();
        points.push(std::array::from_fn(|d| {
            grid.origin[d]
                + (0..3)
                    .map(|a| coords[a][index[a]] * grid.frame[a][d])
                    .sum::<f64>()
        }));
    }

    let mut result = crate::Assembly {
        points,
        tetrahedra: Vec::with_capacity(boxes * 6),
        solid_ids: Vec::with_capacity(boxes * 6),
        ..Default::default()
    };
    let mut skin: BTreeMap<[usize; 3], (u32, [usize; 3], u32)> = BTreeMap::new();

    for ((&block, &owner), tags) in grid.occupied.iter().zip(&grid.owners).zip(&grid.tags) {
        let solid = u32::try_from(owner).map_err(|_| "Too many solids")?;
        let face_offset = *face_offsets.get(owner).ok_or("Invalid solid owner")?;
        let shape = extent(block);
        let nodes = shape.map(|n| n + 1);
        let local: Vec<_> = indices(nodes).map(|i| ids[&key(block, i)]).collect();
        let id = |i| local[linear(i, nodes)];
        let start = result.tetrahedra.len();
        append_tets(&mut result.tetrahedra, shape, false, id);
        result.solid_ids.resize(result.tetrahedra.len(), solid);
        let _ = start;

        let mut boundary = Boundary::default();
        for (side, &local_tag) in tags.iter().enumerate() {
            if local_tag != 0 {
                boundary.append_side(shape, side, face_offset + local_tag, false, id);
            }
        }
        for ([a, b, c, d], tag) in boundary.quads.into_iter().zip(boundary.tags) {
            for face in [[a, b, c], [a, c, d]] {
                let mut fkey = face;
                fkey.sort_unstable();
                if let Some((other, old_face, old_tag)) = skin.remove(&fkey) {
                    if other < solid {
                        result.interfaces.push(old_face);
                        result.interface_solids.push([other, solid]);
                        result.interface_tags.push([old_tag, tag]);
                    } else {
                        result.interfaces.push(face);
                        result.interface_solids.push([solid, other]);
                        result.interface_tags.push([tag, old_tag]);
                    }
                } else {
                    skin.insert(fkey, (solid, face, tag));
                }
            }
        }
    }
    for (_, face, tag) in skin.into_values() {
        result.surface.push(face);
        result.boundary_tags.push(tag);
    }
    Ok(result)
}
