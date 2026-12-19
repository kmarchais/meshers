//! Experimental fixed-boundary Delaunay pass for the Schwarz P study.
//! Input and output use little-endian f64 coordinates and u64 vertex indices.
use meshers_core::{Point, Tet, delaunay::Triangulation, determinant, quality};
use std::fs;
use std::path::Path;
use std::time::Instant;

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn join(parent: &mut [usize], i: usize, j: usize) {
    let a = root(parent, i);
    let b = root(parent, j);
    parent[a] = b;
}

fn components(old: &[Tet], new: &[Tet]) -> Vec<usize> {
    // Cancel common faces between the two meshes first. Else cross the
    // internal face in its own mesh. An unmatched face pins its whole region.
    let outside = old.len() + new.len();
    let mut parent: Vec<_> = (0..=outside).collect();
    let mut faces = Vec::with_capacity(4 * outside);
    for (id, &[a, b, c, d]) in old.iter().chain(new).enumerate() {
        for mut f in [[a, c, b], [a, b, d], [a, d, c], [b, c, d]] {
            let reversed = (f[0] > f[1]) ^ (f[0] > f[2]) ^ (f[1] > f[2]);
            f.sort_unstable();
            faces.push((f, id, reversed));
        }
    }
    faces.sort_unstable_by_key(|r| r.0);
    for group in faces.chunk_by(|a, b| a.0 == b.0) {
        let mut sides = [[None; 2]; 2];
        for &(_, id, rev) in group {
            let slot = &mut sides[usize::from(id >= old.len())][usize::from(rev)];
            assert!(slot.replace(id).is_none(), "nonmanifold face");
        }
        let [mut left, mut right] = sides;
        for (old_face, new_face) in left.iter_mut().zip(&mut right) {
            if let (Some(a), Some(b)) = (*old_face, *new_face) {
                join(&mut parent, a, b);
                *old_face = None;
                *new_face = None;
            }
        }
        for pair in [left, right] {
            match pair {
                [Some(a), Some(b)] => join(&mut parent, a, b),
                [Some(a), None] | [None, Some(a)] => join(&mut parent, a, outside),
                _ => {}
            }
        }
    }
    (0..=outside).map(|i| root(&mut parent, i)).collect()
}

fn select(p: &[Point], old: &[Tet], new: &[Tet]) -> (Vec<Tet>, usize) {
    let ids = components(old, new);
    let mut worst = vec![[f64::INFINITY; 2]; ids.len()];
    for (i, t) in old.iter().chain(new).enumerate() {
        let xyz = t.map(|v| p[v]);
        let q = if determinant(xyz) > 0. {
            quality(xyz)
        } else {
            0.
        };
        let score = &mut worst[ids[i]][usize::from(i >= old.len())];
        *score = score.min(q);
    }
    let take = |i: usize| {
        let [before, after] = worst[ids[i]];
        ids[i] != ids[old.len() + new.len()] && after.is_finite() && after > before + 1e-12
    };
    let mut out: Vec<_> = old
        .iter()
        .enumerate()
        .filter(|(i, _)| !take(*i))
        .map(|(_, t)| *t)
        .collect();
    let removed = old.len() - out.len();
    out.extend(
        new.iter()
            .enumerate()
            .filter(|(i, _)| take(old.len() + i))
            .map(|(_, t)| *t),
    );
    (out, removed)
}

fn read<const N: usize>(path: &Path) -> Vec<[u64; N]> {
    let bytes = fs::read(path).unwrap();
    assert_eq!(bytes.len() % (8 * N), 0);
    bytes
        .chunks_exact(8 * N)
        .map(|row| {
            std::array::from_fn(|i| u64::from_le_bytes(row[8 * i..8 * i + 8].try_into().unwrap()))
        })
        .collect()
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let dir = Path::new(&args[1]);
    let threads: usize = args[2].parse().unwrap();
    let p: Vec<Point> = read(&dir.join("points.bin"))
        .into_iter()
        .map(|r| r.map(f64::from_bits))
        .collect();
    let old: Vec<Tet> = read(&dir.join("tets.bin"))
        .into_iter()
        .map(|r| r.map(|i| usize::try_from(i).unwrap()))
        .collect();
    let order: Vec<_> = read::<1>(&dir.join("order.bin"))
        .into_iter()
        .map(|[v]| usize::try_from(v).unwrap())
        .collect();
    let hints: Vec<_> = if args.get(3).is_some_and(|s| s == "hints") {
        read::<1>(&dir.join("hints.bin"))
            .into_iter()
            .map(|[v]| usize::try_from(v).unwrap())
            .collect()
    } else {
        Vec::new()
    };
    assert_eq!(order.len(), p.len());
    // As in CAD recovery, condition predicate inputs only. Never move a physical node.
    let sites: Vec<_> = order
        .iter()
        .map(|&i| p[i].map(|x| (x * 2f64.powi(40)).round()))
        .collect();
    let start = Instant::now();
    let hull = Triangulation::parallel_with_hints(&sites, threads, 750_000, &hints).unwrap();
    let fill = start.elapsed().as_secs_f64();
    let new: Vec<_> = hull
        .into_cells()
        .into_iter()
        .map(|t| t.map(|i| order[i]))
        .collect();
    let (out, removed) = select(&p, &old, &new);
    let pass = start.elapsed().as_secs_f64();
    assert!(out.len() <= 250_000);
    let bytes: Vec<_> = out
        .iter()
        .flatten()
        .flat_map(|&v| (v as u64).to_le_bytes())
        .collect();
    fs::write(dir.join("out.bin"), bytes).unwrap();
    println!(
        "{}",
        serde_json::json!({"workers":threads,"fill_seconds":fill,"pass_seconds":pass,
        "hull_tets":new.len(),"removed":removed,"added":out.len()+removed-old.len()})
    );
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn accept_only_a_complete_improving_bipyramid() {
        let h = 3_f64.sqrt() / 2.;
        let points = [
            [1., 0., 0.],
            [-0.5, h, 0.],
            [-0.5, -h, 0.],
            [0., 0., 0.3],
            [0., 0., -0.3],
        ];
        let two = [[0, 1, 2, 3], [0, 2, 1, 4]];
        let three = [[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]];
        for t in two.iter().chain(&three) {
            assert!(determinant(t.map(|v| points[v])) > 0.);
        }
        let (improved, removed) = select(&points, &two, &three);
        assert_eq!(removed, 2);
        assert_eq!(improved, three);
        assert_eq!(select(&points, &three, &two).0, three);
        assert_eq!(select(&points, &two, &three[..2]).0, two);
        let mut inverted = three;
        inverted[0].swap(1, 2);
        assert_eq!(select(&points, &two, &inverted[..1]).0, two);
    }
}
