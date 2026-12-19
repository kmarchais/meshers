use meshers_core::{Point, Tet, determinant, quality};
use std::{fs, path::Path};

pub(super) const MIN_GAIN: f64 = 1e-12;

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

// Both study drivers bound vertex and cell counts. Store the orientation
// in the low bit of the incident tet index to keep each face at 16 bytes.
type Face = ([u32; 3], u32);

fn components(old: &[Tet], new: &[Tet], sort: impl FnOnce(&mut [Face])) -> Vec<usize> {
    // Cancel common faces between the two meshes first. Else cross the
    // internal face in its own mesh. An unmatched face pins its whole region.
    let outside = old.len() + new.len();
    assert!(outside <= (1 << 31));
    let mut parent: Vec<_> = (0..=outside).collect();
    let mut faces = Vec::with_capacity(4 * outside);
    for (id, &[a, b, c, d]) in old.iter().chain(new).enumerate() {
        for mut f in [[a, c, b], [a, b, d], [a, d, c], [b, c, d]] {
            let reversed = (f[0] > f[1]) ^ (f[0] > f[2]) ^ (f[1] > f[2]);
            f.sort_unstable();
            faces.push((f.map(|v| v as u32), (id as u32) << 1 | u32::from(reversed)));
        }
    }
    sort(&mut faces);
    for group in faces.chunk_by(|a, b| a.0 == b.0) {
        let mut sides = [[None; 2]; 2];
        for &(_, packed) in group {
            let id = (packed >> 1) as usize;
            let rev = packed & 1 != 0;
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

pub(super) fn select(p: &[Point], old: &[Tet], new: &[Tet]) -> (Vec<Tet>, usize) {
    select_with_sort(p, old, new, |faces| faces.sort_unstable_by_key(|r| r.0))
}

pub(super) fn select_with_sort(
    p: &[Point],
    old: &[Tet],
    new: &[Tet],
    sort: impl FnOnce(&mut [Face]),
) -> (Vec<Tet>, usize) {
    assert!(u32::try_from(p.len()).is_ok());
    let ids = components(old, new, sort);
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
        ids[i] != ids[old.len() + new.len()] && after.is_finite() && after > before + MIN_GAIN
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

pub(super) fn read<const N: usize>(path: &Path) -> Vec<[u64; N]> {
    let bytes = fs::read(path).unwrap();
    assert_eq!(bytes.len() % (8 * N), 0);
    bytes
        .chunks_exact(8 * N)
        .map(|row| {
            std::array::from_fn(|i| u64::from_le_bytes(row[8 * i..8 * i + 8].try_into().unwrap()))
        })
        .collect()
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
        // Equal keys can arrive in either order after the parallel sort.
        // Permute the node IDs as well so this exercises both parity bits.
        let mut permuted = points;
        permuted.swap(0, 1);
        let swap = |tet: Tet| tet.map(|v| if v < 2 { 1 - v } else { v });
        let result = select_with_sort(&permuted, &two.map(swap), &three.map(swap), |faces| {
            faces.reverse();
            faces.sort_by_key(|r| r.0);
        });
        assert_eq!(result, (three.map(swap).to_vec(), 2));
        assert_eq!(improved, three);
        assert_eq!(select(&points, &three, &two).0, three);
        assert_eq!(select(&points, &two, &three[..2]).0, two);
        let mut inverted = three;
        inverted[0].swap(1, 2);
        assert_eq!(select(&points, &two, &inverted[..1]).0, two);
    }
}
