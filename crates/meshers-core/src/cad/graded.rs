//! Advance the three vertical columns of each cap triangle independently.
//! Ordering advances by interval midpoint gives the same diagonal on both
//! sides of every shared strip, even when the columns have different counts.
use super::{CadMesh, Mesh, Point, Section, determinant, norm, sweep_mmg_quality};
use crate::{cross, dot, sub};

fn boundary_columns(
    section: &Section,
    height: f64,
    layers: usize,
    lattice_walls: Option<&[u32]>,
) -> (Vec<(usize, f64)>, Vec<usize>) {
    let n = section.xy.len();
    let mut next = vec![usize::MAX; n];
    let mut width = vec![0.; n];
    for &(a, b, _) in &section.sides {
        let [x, y] = section.xy[a];
        let [u, v] = section.xy[b];
        next[a] = b;
        width[a] = (u - x).hypot(v - y);
    }
    // Resolve the cap spacing through the volume as well. A coarse interior
    // column alongside a tightly sampled rim produces thin tetrahedra.
    let mut edge_sum = vec![0.; n];
    let mut incidence = vec![0; n];
    for &[a, b, c] in &section.triangles {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            let [x, y] = section.xy[i];
            let [u, v] = section.xy[j];
            let length = (u - x).hypot(v - y);
            for k in [i, j] {
                edge_sum[k] += length;
                incidence[k] += 1;
            }
        }
    }
    let mut columns: Vec<_> = edge_sum
        .into_iter()
        .zip(incidence)
        .map(|(sum, n)| {
            let intervals = (height * f64::from(n) / sum).round() as usize;
            (intervals.max(layers), 0.)
        })
        .collect();
    // Walk every closed loop, including holes. Offset alternate interior
    // heights by a quarter step to stagger the wall triangles.
    let mut ranks = Vec::new();
    let mut planar = Vec::new();
    let mut corners = Vec::new();
    if let Some(walls) = lattice_walls {
        ranks.extend(0..n);
        let mut tag_at = vec![0; n];
        for &(a, _, tag) in &section.sides {
            tag_at[a] = tag;
        }
        planar.extend(tag_at.iter().map(|tag| walls.contains(tag)));
        // Start planar strip diagonals at an actual CAD rail when available.
        corners.extend(
            section
                .sides
                .iter()
                .filter_map(|&(a, b, _)| (tag_at[a] != tag_at[b]).then_some(b)),
        );
    }
    let mut rank = 0;
    for start in corners.into_iter().chain(0..n) {
        let mut a = start;
        let mut shift = 0.25;
        while next[a] != usize::MAX {
            let b = std::mem::replace(&mut next[a], usize::MAX);
            let spacing = (width[a] * width[b]).sqrt() * (2. / 3_f64.sqrt());
            let across = lattice_walls.is_some() && planar[a] && planar[b];
            let spacing = if across { spacing * 0.75 } else { spacing };
            let intervals = if across {
                // Both cap rims have the same samples. An even number of rows
                // gives both end strips the same staggered connectivity.
                let pairs = (height / (2. * spacing)).round() as usize;
                pairs.max(layers.div_ceil(2)).saturating_mul(2)
            } else {
                ((height / spacing).round() as usize).max(layers)
            };
            columns[b] = (intervals, if across { 0. } else { shift });
            if !ranks.is_empty() {
                ranks[b] = rank;
                rank += 1;
            }
            shift = -shift;
            a = b;
        }
    }
    if lattice_walls.is_some() {
        // Separate the heights of neighboring interior columns. Equal counts
        // otherwise put three corners on the same level throughout the solid.
        let mut neighbors = vec![Vec::new(); n];
        for tri in &section.triangles {
            for j in 0..3 {
                neighbors[tri[j]].push(tri[(j + 1) % 3]);
            }
        }
        for _ in 0..3 {
            for (i, near) in neighbors.iter().enumerate() {
                if width[i] > 0. {
                    continue;
                }
                let phases = [0., -1. / 3., 1. / 3.];
                let score = |s: f64| {
                    near.iter()
                        .filter(|&&j| columns[j].0 == columns[i].0)
                        .map(|&j| {
                            let d = (s - columns[j].1).abs();
                            d.min(1. - d)
                        })
                        .sum::<f64>()
                };
                columns[i].1 = phases
                    .into_iter()
                    .max_by(|a, b| score(*a).total_cmp(&score(*b)))
                    .unwrap();
            }
        }
    }
    (columns, ranks)
}

#[inline]
fn tet_q_cubed(p: [Point; 4]) -> (f64, f64) {
    let det = determinant(p);
    if det <= 0. {
        return (det, 0.);
    }
    let d01 = sub(p[0], p[1]);
    let d02 = sub(p[0], p[2]);
    let d03 = sub(p[0], p[3]);
    let d12 = sub(p[1], p[2]);
    let d13 = sub(p[1], p[3]);
    let d23 = sub(p[2], p[3]);
    let l2 = dot(d01, d01)
        + dot(d02, d02)
        + dot(d03, d03)
        + dot(d12, d12)
        + dot(d13, d13)
        + dot(d23, d23);
    (det, (det * det) / (l2 * l2 * l2))
}

// Keep cap and feature vertices on their original supports. On a planar
// wall the free vertices may also slide parallel to the cap edge.
fn relax_walls(
    points: &mut [Point],
    tets: &[[usize; 4]],
    walls: &[[usize; 3]],
    freedoms: &[(usize, Option<Point>)],
    axis: Point,
    lattice: bool,
) {
    if freedoms.is_empty() {
        return;
    }
    let mut is_free = vec![false; points.len()];
    for &(v, _) in freedoms {
        is_free[v] = true;
    }
    let mut faces_at = vec![Vec::new(); points.len()];
    let mut cells_at = vec![Vec::new(); points.len()];
    for &face in walls {
        for j in 0..3 {
            let v = face[j];
            if is_free[v] {
                faces_at[v].push([face[(j + 1) % 3], face[(j + 2) % 3]]);
            }
        }
    }
    let mut q3_init = vec![0.0f64; tets.len()];
    for (i, tet) in tets.iter().enumerate() {
        let mut touches_free = false;
        for &v in tet {
            if is_free[v] {
                cells_at[v].push(i);
                touches_free = true;
            }
        }
        if touches_free {
            q3_init[i] = tet_q_cubed(tet.map(|v| points[v])).1;
        }
    }
    // Descend the sum of inverse eighth powers of incident triangle quality. Shorten
    // moves until the surface objective improves and the volume stays valid.
    let (passes, quality_floor) = if lattice { (32, 0.72) } else { (20, 0.85) };
    let floor_cubed = quality_floor * quality_floor * quality_floor;
    for _ in 0..passes {
        let mut any_moved = false;
        for &(v, tangent) in freedoms {
            let at = &faces_at[v];
            if at.is_empty() {
                continue;
            }
            let mut delta = [0.; 3];
            let mut weight = 0.;
            let mut before = 0.;
            let pv = points[v];
            for &[a, b] in at {
                let pa = sub(points[a], pv);
                let pb = sub(points[b], pv);
                let e = sub(pb, pa);
                let n = cross(pa, pb);
                let area2 = dot(n, n);
                let e2 = dot(e, e);
                let l2_sum = dot(pa, pa) + dot(pb, pb) + e2;
                let inv_q2 = (l2_sum * l2_sum) / (12. * area2);
                let inv_q4 = inv_q2 * inv_q2;
                let cost = inv_q4 * inv_q4;
                let half_sum = l2_sum * 0.5;
                let h = cross(n, e);
                for k in 0..3 {
                    delta[k] += cost * ((pa[k] + pb[k]) / half_sum + h[k] / area2);
                }
                weight += cost * (2. / half_sum + e2 / area2);
                before += cost;
            }
            if weight <= 0. || !weight.is_finite() {
                continue;
            }
            let axial = dot(delta, axis);
            let across = tangent.map_or([0.; 3], |t| t.map(|c| c * dot(delta, t)));
            let step: Point = std::array::from_fn(|k| (axial * axis[k] + across[k]) / weight);
            if dot(step, step) < 1e-24 {
                continue;
            }
            for f in [0.8, 0.4, 0.2, 0.1] {
                let trial = std::array::from_fn(|k| pv[k] + f * step[k]);
                let cost: f64 = at
                    .iter()
                    .map(|&[a, b]| {
                        let pa = sub(points[a], trial);
                        let pb = sub(points[b], trial);
                        let e = sub(pa, pb);
                        let n = cross(pa, pb);
                        let l2_sum = dot(pa, pa) + dot(pb, pb) + dot(e, e);
                        let inv_q2 = (l2_sum * l2_sum) / (12. * dot(n, n));
                        let inv_q4 = inv_q2 * inv_q2;
                        inv_q4 * inv_q4
                    })
                    .sum();
                if cost < before
                    && cells_at[v].iter().all(|&i| {
                        let cell = tets[i].map(|n| if n == v { trial } else { points[n] });
                        let (det, q3) = tet_q_cubed(cell);
                        det > 0. && q3 >= floor_cubed * q3_init[i]
                    })
                {
                    points[v] = trial;
                    any_moved = true;
                    break;
                }
            }
        }
        if !any_moved {
            break;
        }
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn sweep(
    section: &Section,
    base: Vec<Point>,
    sweep: Point,
    layers: usize,
    cap_tags: [u32; 2],
    budget: usize,
    planar_tags: &[u32],
    lattice: bool,
    rail_offsets: Option<&[f64]>,
) -> Result<CadMesh, String> {
    let (columns, ranks) =
        boundary_columns(section, norm(sweep), layers, lattice.then_some(planar_tags));
    // Each advance creates exactly one tet at each incident cap triangle.
    let count = section
        .triangles
        .iter()
        .flatten()
        .try_fold(0usize, |n, &i| {
            n.checked_add(columns[i].0).filter(|&v| v <= budget)
        })
        .ok_or("graded CAD sweep exceeds max_tetrahedra")?;
    let mut offsets = Vec::with_capacity(base.len());
    let mut points = Vec::new();
    let mut levels = Vec::new();
    for (col, (&(intervals, shift), p)) in columns.iter().zip(&base).enumerate() {
        offsets.push(points.len());
        // Compare interval midpoints along the physical rail. Two columns
        // on a tilted cap start at different positions along that axis.
        let start = rail_offsets.map_or(0., |h| h[col]);
        for j in 0..=intervals {
            let z = if j == 0 || j == intervals {
                j as f64
            } else {
                j as f64 + shift
            };
            let f = z / intervals as f64;
            levels.push(start + f);
            points.push(std::array::from_fn(|i| p[i] + f * sweep[i]));
        }
    }
    // The global column ID breaks equal-height ties identically at each face.
    let key = |col: usize, node: usize| {
        let middle = if node == offsets[col] + columns[col].0 {
            f64::INFINITY
        } else {
            levels[node] + levels[node + 1]
        };
        let rank = if !lattice {
            col
        } else if (node - offsets[col]).is_multiple_of(2) {
            ranks[col]
        } else {
            usize::MAX - ranks[col]
        };
        (middle, rank, col)
    };
    let mut tets = Vec::with_capacity(count);
    let mut surface = Vec::new();
    let mut boundary_tags = Vec::new();
    for &tri in &section.triangles {
        let mut nodes = tri.map(|i| offsets[i]);
        surface.push([nodes[0], nodes[2], nodes[1]]);
        for _ in 0..tri.iter().map(|&i| columns[i].0).sum() {
            let mut k = 0;
            for j in 1..3 {
                if key(tri[j], nodes[j]) < key(tri[k], nodes[k]) {
                    k = j;
                }
            }
            let tet = [nodes[0], nodes[1], nodes[2], nodes[k] + 1];
            tets.push(tet);
            nodes[k] += 1;
        }
        surface.push(nodes);
        boundary_tags.extend(cap_tags);
    }
    let wall_start = surface.len();
    let mut incoming = vec![0; base.len()];
    for &(_, b, tag) in &section.sides {
        incoming[b] = tag;
    }
    let mut freedoms = Vec::new();
    for &(a, b, tag) in &section.sides {
        let tangent = (incoming[a] == tag && planar_tags.contains(&tag)).then(|| {
            let d = sub(base[b], base[a]);
            let length = norm(d);
            d.map(|c| c / length)
        });
        freedoms.extend((1..columns[a].0).map(|k| (offsets[a] + k, tangent)));
        let (mut i, mut j) = (offsets[a], offsets[b]);
        for _ in 0..columns[a].0 + columns[b].0 {
            let face = if key(a, i) < key(b, j) {
                i += 1;
                [i - 1, j, i]
            } else {
                j += 1;
                [i, j - 1, j]
            };
            surface.push(face);
            boundary_tags.push(tag);
        }
    }
    let height = norm(sweep);
    relax_walls(
        &mut points,
        &tets,
        &surface[wall_start..],
        &freedoms,
        sweep.map(|x| x / height),
        lattice,
    );
    let mut volume = 0.;
    let mut minimum_mmg_quality = 1_f64;
    for tet in &tets {
        let coords = tet.map(|i| points[i]);
        let det = determinant(coords);
        let quality = sweep_mmg_quality(coords, det);
        if !(quality.is_finite() && quality > 0. && det.is_finite() && det > 0.) {
            return Err("degenerate graded CAD tetrahedron on final coordinates".into());
        }
        volume += det / 6.;
        minimum_mmg_quality = minimum_mmg_quality.min(quality);
    }
    Ok(CadMesh {
        mesh: Mesh {
            points,
            tets,
            surface,
        },
        boundary_tags,
        volume,
        minimum_mmg_quality,
        layers,
    })
}
