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
