//! Experimental recovery of closed, oriented, tagged triangle shells.
use meshers_core::{Point, Tet, delaunay, determinant, dot, sub};
use std::collections::{BTreeMap, BTreeSet};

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
fn faces([a, b, c, d]: Tet) -> [Face; 4] {
    [[a, c, b], [a, b, d], [a, d, c], [b, c, d]]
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
    let mut directed = BTreeSet::new();
    let mut seen = BTreeSet::new();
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
    let walls: BTreeMap<_, _> = facets.iter().map(|&(f, _)| (ordered(f), side(f))).collect();
    let mut pending = BTreeMap::<Face, usize>::new();
    let mut adj = vec![Vec::new(); cells.len()];
    let mut outside = BTreeSet::new();
    for (i, &t) in cells.iter().enumerate() {
        for f in faces(t) {
            let k = ordered(f);
            if let Some(&s) = walls.get(&k) {
                if s != side(f) {
                    outside.insert(i);
                }
            } else if let Some(j) = pending.remove(&k) {
                adj[i].push(j);
                adj[j].push(i);
            } else {
                pending.insert(k, i);
            }
        }
    }
    outside.extend(pending.into_values());
    let mut stack: Vec<_> = outside.iter().copied().collect();
    while let Some(i) = stack.pop() {
        for &j in &adj[i] {
            if outside.insert(j) {
                stack.push(j);
            }
        }
    }
    let mut kept = Vec::new();
    let mut skin = BTreeMap::new();
    for (i, t) in cells.into_iter().enumerate() {
        if outside.contains(&i) {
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
/// at its centroid. Recompute the Delaunay fill after each insertion.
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
    let used: BTreeSet<_> = facets.iter().flat_map(|(f, _)| *f).collect();
    if used.len() != points.len() {
        return Err("expected only referenced boundary vertices".into());
    }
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
                missing.len()
            ));
        }
        let present: BTreeSet<_> = all
            .iter()
            .flat_map(|&f| edges(f).map(|[a, b]| [a.min(b), a.max(b)]))
            .collect();
        let missing_edge = missing
            .iter()
            .flat_map(|&i| edges(facets[i].0))
            .map(|[a, b]| [a.min(b), a.max(b)])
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

// Deterministic longest-edge bisection. Every incident tetrahedron sees
// the same order on a common face. Rebuild the boundary with inherited tags.
pub(crate) fn refine(m: &mut Recovered, size: f64, budget: usize) -> Result<(), String> {
    let mut ids = BTreeMap::new();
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
    let mut skin = BTreeMap::new();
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
    m.facets.clear();
    for f in skin.into_values() {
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
}
