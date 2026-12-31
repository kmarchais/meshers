//! Experimental recovery of closed, oriented, tagged triangle shells.
use meshers_core::{Point, Tet, delaunay, determinant, dot, sub};
use std::collections::{BTreeSet, HashMap, HashSet};

type Face = [usize; 3];
fn ordered(mut f: Face) -> Face {
    f.sort_unstable();
    f
}
fn side([a, b, c]: Face) -> bool {
    (a < b) ^ (b < c) ^ (a < c)
}
fn edges([a, b, c]: Face) -> [[usize; 2]; 3] {
    [[a, b], [b, c], [c, a]]
}
fn edge_key(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}
fn faces([a, b, c, d]: Tet) -> [Face; 4] {
    [[a, c, b], [a, b, d], [a, d, c], [b, c, d]]
}
fn tet_edges([a, b, c, d]: Tet) -> [[usize; 2]; 6] {
    [
        edge_key(a, b),
        edge_key(a, c),
        edge_key(a, d),
        edge_key(b, c),
        edge_key(b, d),
        edge_key(c, d),
    ]
}

fn edge_add(map: &mut HashMap<[usize; 2], [usize; 2]>, e: [usize; 2], fi: usize) {
    let entry = map.entry(e).or_insert([usize::MAX; 2]);
    if entry[0] == usize::MAX {
        entry[0] = fi;
    } else {
        debug_assert_eq!(entry[1], usize::MAX);
        entry[1] = fi;
    }
}

fn edge_remove(map: &mut HashMap<[usize; 2], [usize; 2]>, e: [usize; 2], fi: usize) {
    if let Some(entry) = map.get_mut(&e) {
        if entry[0] == fi {
            entry[0] = entry[1];
            entry[1] = usize::MAX;
        } else if entry[1] == fi {
            entry[1] = usize::MAX;
        }
        if entry[0] == usize::MAX {
            map.remove(&e);
        }
    }
}

fn edge_replace(map: &mut HashMap<[usize; 2], [usize; 2]>, e: [usize; 2], old: usize, new: usize) {
    if let Some(entry) = map.get_mut(&e) {
        if entry[0] == old {
            entry[0] = new;
        } else if entry[1] == old {
            entry[1] = new;
        }
    }
}

/// Recovered facets retain the input tag after subdivision. Vertex indices
/// start with the supplied points. Interior fill is linear and single-material.
pub struct Recovered {
    pub points: Vec<Point>,
    pub cells: Vec<Tet>,
    pub facets: Vec<(Face, u32)>,
    pub split_count: usize,
    pub initial_missing: usize,
}

fn check_shell(points: &[Point], facets: &[(Face, u32)]) -> Result<(), String> {
    let mut directed = HashSet::with_capacity(facets.len() * 3);
    let mut seen = HashSet::with_capacity(facets.len());
    for &(f, tag) in facets {
        if tag == 0 || f.iter().any(|&v| v >= points.len()) || !seen.insert(ordered(f)) {
            return Err("invalid or duplicate boundary triangle".into());
        }
        for [a, b] in edges(f) {
            if a == b || !directed.insert([a, b]) {
                return Err("inconsistent boundary winding or incidence".into());
            }
        }
    }
    if directed.is_empty() || directed.iter().any(|&[a, b]| !directed.contains(&[b, a])) {
        return Err("open triangle shell".into());
    }
    Ok(())
}

// Mark every cell touching the outside of a barrier, including voids,
// and flood only across unconstrained faces. Then verify the exact skin.
fn carve(cells: Vec<Tet>, facets: &[(Face, u32)]) -> Result<Vec<Tet>, String> {
    let mut walls = HashMap::with_capacity(facets.len());
    for &(f, _) in facets {
        walls.insert(ordered(f), side(f));
    }
    let mut pending = HashMap::<Face, usize>::with_capacity(cells.len() * 2);
    let mut adj = vec![([0usize; 4], 0u8); cells.len()];
    let mut outside = vec![false; cells.len()];
    let mut stack = Vec::new();
    for (i, &t) in cells.iter().enumerate() {
        for f in faces(t) {
            let k = ordered(f);
            if let Some(&s) = walls.get(&k) {
                if s != side(f) && !outside[i] {
                    outside[i] = true;
                    stack.push(i);
                }
            } else if let Some(j) = pending.remove(&k) {
                let (ni, li) = &mut adj[i];
                ni[*li as usize] = j;
                *li += 1;
                let (nj, lj) = &mut adj[j];
                nj[*lj as usize] = i;
                *lj += 1;
            } else {
                pending.insert(k, i);
            }
        }
    }
    for i in pending.into_values() {
        if !outside[i] {
            outside[i] = true;
            stack.push(i);
        }
    }
    while let Some(i) = stack.pop() {
        let (neighbors, len) = adj[i];
        for &j in &neighbors[..len as usize] {
            if !outside[j] {
                outside[j] = true;
                stack.push(j);
            }
        }
    }
    let mut kept = Vec::with_capacity(cells.len());
    let mut skin = HashMap::with_capacity(facets.len());
    for (i, t) in cells.into_iter().enumerate() {
        if outside[i] {
            continue;
        }
        kept.push(t);
        for f in faces(t) {
            let k = ordered(f);
            if let Some(s) = skin.remove(&k) {
                if s == side(f) {
                    return Err("inconsistent cell orientation".into());
                }
            } else {
                skin.insert(k, side(f));
            }
        }
    }
    if skin != walls {
        return Err("recovered cells do not reproduce the oriented shell".into());
    }
    Ok(kept)
}

/// Fill a valid piecewise-linear complex, including disconnected shells and
/// inward-facing cavity walls. All input points must be boundary vertices.
/// Bisect a missing edge on both incident faces, or split a missing triangle
/// at its centroid. Incrementally update the Delaunay cavities after each insertion.
///
/// # Errors
/// A bounded prototype. Rejects invalid topology, numerical degeneracies,
/// budget exhaustion or a shell that cannot be recovered within max_splits.
/// Input must be free of self-intersections. No automatic surface repair.
pub fn recover(
    mut points: Vec<Point>,
    mut facets: Vec<(Face, u32)>,
    max_tets: usize,
    max_splits: usize,
) -> Result<Recovered, String> {
    check_shell(&points, &facets)?;
    let mut used = vec![false; points.len()];
    for &(f, _) in &facets {
        for v in f {
            used[v] = true;
        }
    }
    if used.contains(&false) {
        return Err("expected only referenced boundary vertices".into());
    }
    let mut hull = delaunay::IncrementalHull::new(&points, 1, max_tets, &[])?;
    let mut face_counts = HashMap::<Face, u32>::with_capacity(facets.len() * 4);
    let mut edge_counts = HashMap::<[usize; 2], u32>::with_capacity(facets.len() * 3);
    hull.for_each_tet(|t| {
        for f in faces(t) {
            *face_counts.entry(ordered(f)).or_insert(0) += 1;
        }
        for e in tet_edges(t) {
            *edge_counts.entry(e).or_insert(0) += 1;
        }
    });
    let mut facet_by_face = HashMap::<Face, usize>::with_capacity(facets.len());
    let mut edge_facets = HashMap::<[usize; 2], [usize; 2]>::with_capacity(facets.len() * 2);
    let mut missing_set = BTreeSet::new();
    for (i, &(f, _)) in facets.iter().enumerate() {
        let k = ordered(f);
        facet_by_face.insert(k, i);
        if !face_counts.contains_key(&k) {
            missing_set.insert(i);
        }
        for [a, b] in edges(f) {
            edge_add(&mut edge_facets, edge_key(a, b), i);
        }
    }
    let mut initial_missing = 0;
    for round in 0..=max_splits {
        if round == 0 {
            initial_missing = missing_set.len();
        }
        if missing_set.is_empty() {
            let cells = carve(hull.into_cells(), &facets)?;
            if cells
                .iter()
                .any(|t| determinant(t.map(|i| points[i])) <= 0.)
            {
                return Err("nonpositive cell".into());
            }
            return Ok(Recovered {
                points,
                cells,
                facets,
                split_count: round,
                initial_missing,
            });
        }
        if round == max_splits {
            return Err(format!(
                "{} missing facets after {round} splits",
                missing_set.len()
            ));
        }
        let missing_edge = missing_set
            .iter()
            .flat_map(|&i| edges(facets[i].0))
            .map(|[a, b]| edge_key(a, b))
            .find(|e| !edge_counts.contains_key(e));
        let (new_point, hint) = if let Some([a, b]) = missing_edge {
            (
                std::array::from_fn(|k| (points[a][k] + points[b][k]) * 0.5),
                Some(a),
            )
        } else {
            let fi = *missing_set.first().unwrap();
            let [a, b, c] = facets[fi].0;
            (
                std::array::from_fn(|k| (points[a][k] + points[b][k] + points[c][k]) / 3.),
                Some(a),
            )
        };
        let id = hull.insert_point_delta(new_point, hint, max_tets, |added, t| {
            if added {
                for f in faces(t) {
                    let k = ordered(f);
                    let entry = face_counts.entry(k).or_insert(0);
                    if *entry == 0
                        && let Some(&fi) = facet_by_face.get(&k)
                    {
                        missing_set.remove(&fi);
                    }
                    *entry += 1;
                }
                for e in tet_edges(t) {
                    *edge_counts.entry(e).or_insert(0) += 1;
                }
            } else {
                for f in faces(t) {
                    let k = ordered(f);
                    if let Some(count) = face_counts.get_mut(&k) {
                        *count -= 1;
                        if *count == 0 {
                            face_counts.remove(&k);
                            if let Some(&fi) = facet_by_face.get(&k) {
                                missing_set.insert(fi);
                            }
                        }
                    }
                }
                for e in tet_edges(t) {
                    if let Some(count) = edge_counts.get_mut(&e) {
                        *count -= 1;
                        if *count == 0 {
                            edge_counts.remove(&e);
                        }
                    }
                }
            }
        })?;
        points.push(new_point);
        debug_assert_eq!(id + 1, points.len());
        if let Some([a, b]) = missing_edge {
            let mut pair = edge_facets.remove(&[a, b]).unwrap();
            debug_assert!(pair[0] != usize::MAX && pair[1] != usize::MAX);
            if pair[0] > pair[1] {
                pair.swap(0, 1);
            }
            for i in pair {
                let (mut f, tag) = facets[i];
                facet_by_face.remove(&ordered(f));
                missing_set.remove(&i);
                while f[2] == a || f[2] == b {
                    f.rotate_left(1);
                }
                let f1 = [f[0], id, f[2]];
                let f2 = [id, f[1], f[2]];
                let j = facets.len();
                facets[i] = (f1, tag);
                facets.push((f2, tag));
                let k1 = ordered(f1);
                let k2 = ordered(f2);
                facet_by_face.insert(k1, i);
                facet_by_face.insert(k2, j);
                if !face_counts.contains_key(&k1) {
                    missing_set.insert(i);
                }
                if !face_counts.contains_key(&k2) {
                    missing_set.insert(j);
                }
                edge_replace(&mut edge_facets, edge_key(f[1], f[2]), i, j);
                edge_add(&mut edge_facets, edge_key(f[0], id), i);
                edge_add(&mut edge_facets, edge_key(id, f[1]), j);
                edge_add(&mut edge_facets, edge_key(id, f[2]), i);
                edge_add(&mut edge_facets, edge_key(id, f[2]), j);
            }
        } else {
            let fi = *missing_set.first().unwrap();
            let ([a, b, c], tag) = facets.swap_remove(fi);
            let moved_from = facets.len();
            facet_by_face.remove(&ordered([a, b, c]));
            missing_set.remove(&fi);
            for [u, v] in edges([a, b, c]) {
                edge_remove(&mut edge_facets, edge_key(u, v), fi);
            }
            if fi < moved_from {
                let moved_f = facets[fi].0;
                facet_by_face.insert(ordered(moved_f), fi);
                if missing_set.remove(&moved_from) {
                    missing_set.insert(fi);
                }
                for [u, v] in edges(moved_f) {
                    edge_replace(&mut edge_facets, edge_key(u, v), moved_from, fi);
                }
            }
            for [u, v] in edges([a, b, c]) {
                let j = facets.len();
                let nf = [u, v, id];
                facets.push((nf, tag));
                let kn = ordered(nf);
                facet_by_face.insert(kn, j);
                if !face_counts.contains_key(&kn) {
                    missing_set.insert(j);
                }
                edge_add(&mut edge_facets, edge_key(u, v), j);
                edge_add(&mut edge_facets, edge_key(v, id), j);
                edge_add(&mut edge_facets, edge_key(id, u), j);
            }
        }
    }
    unreachable!()
}

// Deterministic longest-edge bisection. Every incident tetrahedron sees
// the same order on a common face. Rebuild the boundary with inherited tags.
pub(crate) fn refine(m: &mut Recovered, size: f64, budget: usize) -> Result<(), String> {
    let mut ids = HashMap::new();
    let mut stack = std::mem::take(&mut m.cells);
    let mut masks = vec![0u32; m.points.len()];
    for &(f, tag) in &m.facets {
        for v in f {
            masks[v] |= 1 << (tag - 1);
        }
    }
    while let Some(t) = stack.pop() {
        let mut longest = None;
        let mut length = size * size;
        for i in 1..4 {
            for j in 0..i {
                let (a, b) = (t[i].min(t[j]), t[i].max(t[j]));
                let e = sub(m.points[a], m.points[b]);
                let l = dot(e, e);
                if l > length || (l == length && longest.is_some_and(|old| [a, b] < old)) {
                    longest = Some([a, b]);
                    length = l;
                }
            }
        }
        let Some([a, b]) = longest else {
            m.cells.push(t);
            continue;
        };
        if m.cells.len() + stack.len() + 2 > budget {
            return Err("refinement exceeds max_tetrahedra".into());
        }
        let id = *ids.entry([a, b]).or_insert_with(|| {
            let id = m.points.len();
            m.points.push(std::array::from_fn(|k| {
                (m.points[a][k] + m.points[b][k]) * 0.5
            }));
            masks.push(masks[a] & masks[b]);
            id
        });
        if m.points[id] == m.points[a] || m.points[id] == m.points[b] {
            return Err("edge below coordinate precision".into());
        }
        for v in [a, b] {
            stack.push(t.map(|i| if i == v { id } else { i }));
        }
    }
    let mut skin = HashMap::with_capacity(m.facets.len() * 2);
    for &t in &m.cells {
        for f in faces(t) {
            if let Some(other) = skin.remove(&ordered(f)) {
                if side(other) == side(f) {
                    return Err("invalid refined cell pair".into());
                }
            } else {
                skin.insert(ordered(f), f);
            }
        }
    }
    let mut ordered_skin: Vec<(Face, Face)> = skin.into_iter().collect();
    ordered_skin.sort_unstable_by_key(|&(k, _)| k);
    m.facets.clear();
    for (_, f) in ordered_skin {
        let mask = f.iter().fold(u32::MAX, |m, &v| m & masks[v]);
        if mask.count_ones() != 1 {
            return Err("unmatched refined boundary face".into());
        }
        m.facets.push((f, mask.trailing_zeros() + 1));
    }
    check_shell(&m.points, &m.facets)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn recover_reference(
        mut points: Vec<Point>,
        mut facets: Vec<(Face, u32)>,
        max_tets: usize,
        max_splits: usize,
    ) -> Result<Recovered, String> {
        check_shell(&points, &facets)?;
        let mut initial_missing = 0;
        for round in 0..=max_splits {
            let mesh = delaunay::generate(&points, 1, max_tets)?;
            let all: BTreeSet<_> = mesh
                .tets
                .iter()
                .flat_map(|&t| faces(t).map(ordered))
                .collect();
            let missing: Vec<_> = facets
                .iter()
                .enumerate()
                .filter(|(_, (f, _))| !all.contains(&ordered(*f)))
                .map(|(i, _)| i)
                .collect();
            if round == 0 {
                initial_missing = missing.len();
            }
            if missing.is_empty() {
                let cells = carve(mesh.tets, &facets)?;
                return Ok(Recovered {
                    points,
                    cells,
                    facets,
                    split_count: round,
                    initial_missing,
                });
            }
            if round == max_splits {
                return Err(format!(
                    "{} missing facets after {round} splits",
                    missing.len()
                ));
            }
            let present: BTreeSet<_> = all
                .iter()
                .flat_map(|&f| edges(f).map(|[a, b]| edge_key(a, b)))
                .collect();
            let missing_edge = missing
                .iter()
                .flat_map(|&i| edges(facets[i].0))
                .map(|[a, b]| edge_key(a, b))
                .find(|e| !present.contains(e));
            let id = points.len();
            if let Some([a, b]) = missing_edge {
                let mid = std::array::from_fn(|k| (points[a][k] + points[b][k]) * 0.5);
                points.push(mid);
                for i in 0..facets.len() {
                    let (mut f, tag) = facets[i];
                    if f.contains(&a) && f.contains(&b) {
                        while f[2] == a || f[2] == b {
                            f.rotate_left(1);
                        }
                        facets[i] = ([f[0], id, f[2]], tag);
                        facets.push(([id, f[1], f[2]], tag));
                    }
                }
            } else {
                let ([a, b, c], tag) = facets.swap_remove(missing[0]);
                points.push(std::array::from_fn(|k| {
                    (points[a][k] + points[b][k] + points[c][k]) / 3.
                }));
                for [u, v] in edges([a, b, c]) {
                    facets.push(([u, v, id], tag));
                }
            }
        }
        unreachable!()
    }

    fn dented_shell(nx: usize, ny: usize) -> (Vec<Point>, Vec<(Face, u32)>) {
        // Closed, strictly convex-sided shell with a smooth concave dimple on
        // the top face that forces genuine Steiner edge/face splits.
        let mut points = Vec::new();
        let mut grid_bot = vec![vec![0usize; ny + 1]; nx + 1];
        let mut grid_top = vec![vec![0usize; ny + 1]; nx + 1];
        for i in 0..=nx {
            let u = i as f64 / nx as f64;
            for j in 0..=ny {
                let v = j as f64 / ny as f64;
                let bow = 0.08 * (u * (1. - u) + v * (1. - v));
                let sx = if i == 0 {
                    -0.05 * v * (1. - v)
                } else if i == nx {
                    1. + 0.05 * v * (1. - v)
                } else {
                    u
                };
                let sy = if j == 0 {
                    -0.05 * u * (1. - u)
                } else if j == ny {
                    1. + 0.05 * u * (1. - u)
                } else {
                    v
                };
                let r2 = (u - 0.5).powi(2) + (v - 0.5).powi(2);
                let dent = 0.22 * (-28. * r2).exp();
                grid_bot[i][j] = points.len();
                points.push([sx, sy, -bow]);
                grid_top[i][j] = points.len();
                points.push([sx, sy, 1.0 + bow - dent]);
            }
        }
        let mut facets = Vec::new();
        for i in 0..nx {
            for j in 0..ny {
                // Bottom (normal -z)
                let (b00, b10, b11, b01) = (
                    grid_bot[i][j],
                    grid_bot[i + 1][j],
                    grid_bot[i + 1][j + 1],
                    grid_bot[i][j + 1],
                );
                facets.push(([b00, b11, b10], 1));
                facets.push(([b00, b01, b11], 1));
                // Top (normal +z)
                let (t00, t10, t11, t01) = (
                    grid_top[i][j],
                    grid_top[i + 1][j],
                    grid_top[i + 1][j + 1],
                    grid_top[i][j + 1],
                );
                facets.push(([t00, t10, t11], 2));
                facets.push(([t00, t11, t01], 2));
            }
        }
        // Sides: y=0 (normal -y), y=1 (normal +y), x=0 (normal -x), x=1 (normal +x)
        for i in 0..nx {
            let (b0, b1, t0, t1) = (
                grid_bot[i][0],
                grid_bot[i + 1][0],
                grid_top[i][0],
                grid_top[i + 1][0],
            );
            facets.push(([b0, b1, t1], 3));
            facets.push(([b0, t1, t0], 3));
            let (b0, b1, t0, t1) = (
                grid_bot[i][ny],
                grid_bot[i + 1][ny],
                grid_top[i][ny],
                grid_top[i + 1][ny],
            );
            facets.push(([b0, t1, b1], 4));
            facets.push(([b0, t0, t1], 4));
        }
        for j in 0..ny {
            let (b0, b1, t0, t1) = (
                grid_bot[0][j],
                grid_bot[0][j + 1],
                grid_top[0][j],
                grid_top[0][j + 1],
            );
            facets.push(([b0, t1, b1], 5));
            facets.push(([b0, t0, t1], 5));
            let (b0, b1, t0, t1) = (
                grid_bot[nx][j],
                grid_bot[nx][j + 1],
                grid_top[nx][j],
                grid_top[nx][j + 1],
            );
            facets.push(([b0, b1, t1], 6));
            facets.push(([b0, t1, t0], 6));
        }
        // Keep only referenced vertices.
        let mut map = BTreeMap::new();
        let mut compact = Vec::new();
        for (f, _) in &mut facets {
            for v in f.iter_mut() {
                let id = *map.entry(*v).or_insert_with(|| {
                    let id = compact.len();
                    compact.push(points[*v]);
                    id
                });
                *v = id;
            }
        }
        (compact, facets)
    }

    #[test]
    fn rejects_open_and_reversed_shells() {
        let p = vec![[0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        let mut f = faces([0, 1, 2, 3]).map(|t| (t, 1)).to_vec();
        assert!(recover(p.clone(), f[1..].to_vec(), 20, 0).is_err());
        for (t, _) in &mut f {
            t.swap(0, 1);
        }
        assert!(recover(p, f, 20, 0).is_err());
    }
    #[test]
    fn inward_shell_removes_sealed_void() {
        let p = vec![
            [0.; 3],
            [8., 0., 0.],
            [0., 8., 0.],
            [0., 0., 8.],
            [1., 1., 1.],
            [2., 1., 1.],
            [1., 2., 1.],
            [1., 1., 2.],
        ];
        let mut f = faces([0, 1, 2, 3]).map(|t| (t, 1)).to_vec();
        f.extend(faces([5, 4, 6, 7]).map(|t| (t, 2)));
        let m = recover(p, f, 200, 12).unwrap();
        let v = m
            .cells
            .iter()
            .map(|t| determinant(t.map(|i| m.points[i])))
            .sum::<f64>();
        assert!((v - 511.).abs() < 1e-10);
        assert_eq!(m.facets.iter().filter(|(_, tag)| *tag == 2).count(), 4);
    }
    #[test]
    fn missing_cube_diagonal_splits_both_facets() {
        let p: Vec<Point> = (0..8)
            .map(|i| std::array::from_fn(|k| ((i >> k) & 1) as f64))
            .collect();
        let mut f: Vec<_> = delaunay::generate(&p, 1, 100)
            .unwrap()
            .surface
            .into_iter()
            .filter(|t| t.iter().any(|&v| v >= 4))
            .map(|t| (t, 1))
            .collect();
        f.extend([([0, 2, 3], 2), ([0, 3, 1], 2)]);
        assert!(recover(p.clone(), f.clone(), 100, 0).is_err());
        let m = recover(p, f, 100, 8).unwrap();
        assert_eq!(m.initial_missing, 2);
        assert_eq!(m.split_count, 1);
        assert_eq!(m.facets.iter().filter(|(_, tag)| *tag == 2).count(), 4);
    }
    #[test]
    fn incremental_recovery_and_refine_match_reference_bit_for_bit() {
        let (p, f) = dented_shell(6, 6);
        let expected = recover_reference(p.clone(), f.clone(), 20_000, 64).unwrap();
        let mut actual = recover(p, f, 20_000, 64).unwrap();
        assert!(actual.split_count > 0);
        assert_eq!(actual.initial_missing, expected.initial_missing);
        assert_eq!(actual.split_count, expected.split_count);
        assert_eq!(actual.points, expected.points);
        assert_eq!(actual.facets, expected.facets);
        assert_eq!(actual.cells, expected.cells);
        let vol_before: f64 = actual
            .cells
            .iter()
            .map(|t| determinant(t.map(|i| actual.points[i])))
            .sum();
        refine(&mut actual, 0.45, 50_000).unwrap();
        let vol_after: f64 = actual
            .cells
            .iter()
            .map(|t| determinant(t.map(|i| actual.points[i])))
            .sum();
        assert!((vol_after - vol_before).abs() < 1e-10);
        assert!(
            actual
                .facets
                .windows(2)
                .all(|w| ordered(w[0].0) < ordered(w[1].0))
        );
    }
    #[test]
    #[ignore = "release performance benchmark; run with --release -- --ignored --nocapture"]
    fn bench_recovery_dented_shells() {
        for (nx, ny, max_splits, run_ref) in [
            (6, 6, 64, true),
            (10, 10, 128, true),
            (14, 14, 256, true),
            (20, 20, 512, false),
        ] {
            let (p, f) = dented_shell(nx, ny);
            let mut fast_times = Vec::new();
            let mut last_fast = None;
            for _ in 0..3 {
                let t0 = std::time::Instant::now();
                let m = recover(p.clone(), f.clone(), 200_000, max_splits).unwrap();
                fast_times.push(t0.elapsed().as_secs_f64() * 1e3);
                last_fast = Some(m);
            }
            fast_times.sort_by(f64::total_cmp);
            let fast = last_fast.unwrap();
            let ref_ms = if run_ref {
                let t0 = std::time::Instant::now();
                match recover_reference(p.clone(), f.clone(), 200_000, max_splits) {
                    Ok(r) => {
                        let ms = t0.elapsed().as_secs_f64() * 1e3;
                        assert_eq!(fast.points, r.points);
                        assert_eq!(fast.facets, r.facets);
                        assert_eq!(fast.cells, r.cells);
                        Some(ms)
                    }
                    Err(err) => {
                        eprintln!("  (reference failed: {err})");
                        None
                    }
                }
            } else {
                None
            };
            let speedup = ref_ms.map_or(String::from("n/a"), |r| {
                format!("{:.1}x (ref={r:.1}ms)", r / fast_times[1])
            });
            eprintln!(
                "BENCH recovery_dented_{nx}x{ny}: in_pts={} in_facets={} out_pts={} cells={} init_missing={} splits={} median_ms={:.3} speedup={speedup}",
                p.len(),
                f.len(),
                fast.points.len(),
                fast.cells.len(),
                fast.initial_missing,
                fast.split_count,
                fast_times[1],
            );
        }
    }
}
