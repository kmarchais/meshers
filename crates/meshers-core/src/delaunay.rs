//! Experimental incremental Delaunay tetrahedralization of a point set.
//! A visible hull triangle plays the role of a conflicting infinite cell.
//! This avoids a finite super-tetrahedron cutting off thin hull elements.
use crate::{Mesh, Point, Tet, determinant};
use rayon::prelude::*;
use robust::{Coord3D, insphere, orient3d};
use std::collections::{BTreeMap, BTreeSet};

type Face = [usize; 3];
type Shell = BTreeMap<Face, Face>;

fn coord([x, y, z]: Point) -> Coord3D<f64> {
    Coord3D { x, y, z }
}
fn faces([a, b, c, d]: Tet) -> [Face; 4] {
    [[a, c, b], [a, b, d], [a, d, c], [b, c, d]]
}
fn toggle(shell: &mut Shell, f: Face) {
    let mut key = f;
    key.sort_unstable();
    if shell.remove(&key).is_none() {
        shell.insert(key, f);
    }
}

fn seed(p: &[Coord3D<f64>]) -> Result<Tet, String> {
    let a = p[0];
    let b = p[1];
    let axes = |p: Coord3D<f64>| [p.x, p.y, p.z];
    let noncollinear = |&c: &Coord3D<f64>| {
        (0..3).any(|i| {
            let project = |x| robust::Coord {
                x: axes(x)[i],
                y: axes(x)[(i + 1) % 3],
            };
            robust::orient2d(project(a), project(b), project(c)) != 0.
        })
    };
    let c = p.iter().position(noncollinear).ok_or("collinear input")?;
    let d = p
        .iter()
        .position(|&x| orient3d(a, b, p[c], x) != 0.)
        .ok_or("coplanar input")?;
    Ok(if orient3d(a, b, p[c], p[d]) < 0. {
        [0, 1, c, d]
    } else {
        [1, 0, c, d]
    })
}

/// Fill the convex hull, retaining input vertex indices. A strict in-sphere
/// comparison resolves cospherical ties in insertion order. Parallelize only
/// conflict detection, then commit the cavity in deterministic order.
/// This reference implementation scans all live cells per insertion.
///
/// # Errors
/// Rejects duplicate, nonfinite, degenerate or extreme-scale input, and
/// budgets below the peak number of live tetrahedra. Use ordinary CAD units.
pub fn generate(points: &[Point], threads: usize, max_tets: usize) -> Result<Mesh, String> {
    if points.len() < 4 || !(1..=256).contains(&threads) || max_tets == 0 {
        return Err("need four points, 1..=256 workers and a positive cell budget".into());
    }
    let mut unique = BTreeSet::new();
    for &p in points {
        if p.iter()
            .any(|&v| !v.is_finite() || v.abs() > 1e30 || (v != 0. && v.abs() < 1e-30))
        {
            return Err("nonfinite or extreme coordinates".into());
        }
        if !unique.insert(p.map(|v| if v == 0. { 0 } else { v.to_bits() })) {
            return Err("duplicate vertex".into());
        }
    }
    let p: Vec<_> = points.iter().copied().map(coord).collect();
    let first = seed(&p)?;
    let mut cells = vec![first];
    let mut hull = Shell::new();
    for f in faces(first) {
        toggle(&mut hull, f);
    }
    let mut pool = None;
    let mut bad = Vec::new();
    for (i, &x) in p.iter().enumerate() {
        if first.contains(&i) {
            continue;
        }
        // Meshers uses a positive scalar triple product. The robust predicate
        // uses the opposite orientation, hence the swap of a and b.
        let conflict = |&[a, b, c, d]: &Tet| insphere(p[b], p[a], p[c], p[d], x) > 0.;
        bad.clear();
        if threads > 1 && cells.len() >= 2048 {
            if pool.is_none() {
                pool = Some(
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(threads)
                        .build()
                        .map_err(|e| e.to_string())?,
                );
            }
            let pool = pool.as_ref().unwrap();
            pool.install(|| {
                cells
                    .par_iter()
                    .with_min_len(256)
                    .map(conflict)
                    .collect_into_vec(&mut bad)
            });
        } else {
            bad.extend(cells.iter().map(conflict));
        }
        let mut front = Shell::new();
        // A strictly interior insertion leaves the hull unchanged. Keep the
        // full update for coplanar points, which can split a hull facet.
        let mut interior = true;
        for &[a, b, c] in hull.values() {
            let side = orient3d(p[a], p[b], p[c], x);
            interior &= side > 0.;
            if side < 0. {
                toggle(&mut front, [a, c, b]);
            }
        }
        let mut flags = bad.iter();
        cells.retain(|&t| {
            if !*flags.next().unwrap() {
                return true;
            }
            for [a, b, c] in faces(t) {
                toggle(&mut front, [a, b, c]);
                if !interior {
                    toggle(&mut hull, [a, c, b]);
                }
            }
            false
        });
        // A point on a hull facet replaces its triangulation. Its old
        // coplanar faces have zero height and do not produce volume cells.
        front.retain(|_, &mut [a, b, c]| orient3d(p[a], p[b], p[c], x) != 0.);
        if front.is_empty() {
            return Err("empty insertion cavity".into());
        }
        if front.len() > max_tets - cells.len() {
            return Err("Delaunay cell budget exceeded".into());
        }
        for [a, b, c] in front.into_values() {
            let t = [a, c, b, i];
            if orient3d(p[a], p[c], p[b], x) >= 0. {
                return Err("invalid insertion cavity orientation".into());
            }
            cells.push(t);
            if !interior {
                for f in faces(t) {
                    toggle(&mut hull, f);
                }
            }
        }
    }
    if cells
        .iter()
        .any(|t| determinant(t.map(|v| points[v])) <= 0.)
    {
        return Err("unresolved cell on final coordinates".into());
    }
    Ok(Mesh {
        points: points.to_vec(),
        tets: cells,
        surface: hull.into_values().collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn audit(m: &Mesh) {
        let p: Vec<_> = m.points.iter().copied().map(coord).collect();
        let mut used = BTreeSet::new();
        let mut skin = Shell::new();
        for &t in &m.tets {
            used.extend(t);
            let [a, b, c, d] = t.map(|i| p[i]);
            assert!(orient3d(b, a, c, d) > 0.);
            assert!(p.iter().all(|&x| insphere(b, a, c, d, x) <= 0.));
            for f in faces(t) {
                toggle(&mut skin, f);
            }
        }
        assert_eq!(used.len(), p.len());
        assert_eq!(skin.into_values().collect::<Vec<_>>(), m.surface);
        for &[a, b, c] in &m.surface {
            assert!(p.iter().all(|&x| orient3d(p[a], p[b], p[c], x) >= 0.));
        }
    }
    #[test]
    fn interior_insertions_keep_the_hull_until_a_facet_is_split() {
        let mut points = vec![[0.; 3], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        let initial = generate(&points, 1, 100).unwrap();
        points.extend([
            [0.125, 0.125, 0.125],
            [0.25, 0.25, 0.25],
            [0.125, 0.25, 0.125],
        ]);
        let inside = generate(&points, 1, 100).unwrap();
        audit(&inside);
        assert_eq!(inside.surface, initial.surface);
        points.push([0.25, 0.25, 0.]);
        let on_face = generate(&points, 1, 100).unwrap();
        audit(&on_face);
        assert_eq!(on_face.surface.len(), 6);
    }
    #[test]
    fn coplanar_prefix_cube_and_on_face_insertions() {
        let mut p: Vec<_> = (0..8)
            .map(|i| std::array::from_fn(|k| ((i >> k) & 1) as f64))
            .collect();
        p.extend([[0.5, 0.5, 0.], [0.5, 0.5, 0.5], [1., 0.5, 0.]]);
        let m = generate(&p, 1, 100).unwrap();
        audit(&m);
        assert!(
            (m.tets
                .iter()
                .map(|t| determinant(t.map(|i| p[i])))
                .sum::<f64>()
                - 6.)
                .abs()
                < 1e-12
        );
    }
    #[test]
    fn serial_and_parallel_agree() {
        let mut state = 7981_u64;
        let p: Vec<_> = (0..380)
            .map(|_| {
                std::array::from_fn(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                    (state >> 32) as f64 / u32::MAX as f64
                })
            })
            .collect();
        let m = generate(&p, 1, 4000).unwrap();
        assert!(m.tets.len() > 2048);
        audit(&m);
        let other = generate(&p, 4, 4000).unwrap();
        assert_eq!(m.tets, other.tets);
        assert_eq!(m.surface, other.surface);
    }
    #[test]
    fn rejects_invalid_inputs() {
        let mut p = [
            [0.; 3],
            [1., 0., 0.],
            [0., 1., 0.],
            [1., 1., 0.],
            [0., 0., 1.],
        ];
        assert!(generate(&p[..4], 1, 100).is_err());
        assert!(generate(&p, 1, 1).is_err());
        p[4] = [-0., 0., 0.];
        assert!(generate(&p, 1, 100).is_err());
        p[4][0] = f64::NAN;
        assert!(generate(&p, 1, 100).is_err());
    }
}
