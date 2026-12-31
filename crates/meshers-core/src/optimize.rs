//! Local vertex optimization, with translated boundary nodes moved as one group.
#[path = "optimize_batch.rs"]
mod batch;
use crate::accelerator::Group;
use crate::{Mesh, Point, cross, determinant, dot, norm, sub};
use rayon::prelude::*;
use std::collections::BTreeMap;

#[inline]
fn group_contains(members: &[usize], i: usize) -> bool {
    if members.len() == 1 {
        members[0] == i
    } else {
        members.contains(&i)
    }
}

#[inline]
fn tet_edge_l2(p: [Point; 4]) -> f64 {
    let d01 = sub(p[0], p[1]);
    let d02 = sub(p[0], p[2]);
    let d03 = sub(p[0], p[3]);
    let d12 = sub(p[1], p[2]);
    let d13 = sub(p[1], p[3]);
    let d23 = sub(p[2], p[3]);
    dot(d01, d01) + dot(d02, d02) + dot(d03, d03) + dot(d12, d12) + dot(d13, d13) + dot(d23, d23)
}

#[inline]
fn tet_det_grad(p: [Point; 4], corner: usize) -> Point {
    let e1 = sub(p[1], p[0]);
    let e2 = sub(p[2], p[0]);
    let e3 = sub(p[3], p[0]);
    match corner {
        1 => cross(e2, e3),
        2 => cross(e3, e1),
        3 => cross(e1, e2),
        _ => {
            let g1 = cross(e2, e3);
            let g2 = cross(e3, e1);
            let g3 = cross(e1, e2);
            [
                -(g1[0] + g2[0] + g3[0]),
                -(g1[1] + g2[1] + g3[1]),
                -(g1[2] + g2[2] + g3[2]),
            ]
        }
    }
}

#[inline]
fn tet_l2_grad(p: [Point; 4], corner: usize) -> Point {
    let sum = [
        p[0][0] + p[1][0] + p[2][0] + p[3][0],
        p[0][1] + p[1][1] + p[2][1] + p[3][1],
        p[0][2] + p[1][2] + p[2][2] + p[3][2],
    ];
    let pk = p[corner];
    [
        2. * (4. * pk[0] - sum[0]),
        2. * (4. * pk[1] - sum[1]),
        2. * (4. * pk[2] - sum[2]),
    ]
}

fn finite_difference(lo: f64, hi: f64) -> f64 {
    if lo.is_finite() && hi.is_finite() {
        lo - hi
    } else {
        0.
    }
}

fn project_direction(mut g: Point, locked: [bool; 3], wall_normal: Option<Point>) -> Point {
    for a in 0..3 {
        if locked[a] {
            g[a] = 0.;
        }
    }
    if let Some(mut n) = wall_normal {
        for a in 0..3 {
            if locked[a] {
                n[a] = 0.;
            }
        }
        let n2 = dot(n, n);
        if n2 > 1e-16 {
            let scale = dot(g, n) / n2;
            for a in 0..3 {
                g[a] -= scale * n[a];
            }
        }
    }
    g
}

fn projection_level(
    value: f64,
    on_wall: bool,
    threshold: f64,
    geometry: &impl crate::geometry::Geometry,
) -> Option<f64> {
    let residual = if geometry.band() {
        (value.abs() - threshold).abs()
    } else {
        value.abs()
    };
    (on_wall || residual < 1e-8).then_some(geometry.level(value, threshold))
}

fn project(
    mut p: Point,
    original: Point,
    level: Option<f64>,
    geometry: &impl crate::geometry::Geometry,
) -> Option<Point> {
    let locked = geometry.locked(original);
    for a in 0..3 {
        if locked[a] {
            p[a] = original[a];
        }
    }
    if let Some(level) = level {
        for _ in 0..8 {
            let (raw, mut g) = geometry.value_and_gradient(p);
            let value = raw - level;
            if value.abs() < 1e-13 {
                return geometry.contains(p).then_some(p);
            }
            for a in 0..3 {
                if locked[a] {
                    g[a] = 0.;
                }
            }
            let g2 = dot(g, g);
            if g2 < 1e-16 {
                return None;
            }
            for a in 0..3 {
                p[a] -= value * g[a] / g2;
            }
        }
        if (geometry.value(p) - level).abs() > 1e-11 {
            return None;
        }
    }
    geometry.contains(p).then_some(p)
}

#[allow(clippy::too_many_arguments)]
pub fn optimize(
    mesh: &mut Mesh,
    threshold: f64,
    h: f64,
    passes: usize,
    surface_weight: f64,
    threads: usize,
    accelerator: Option<&dyn crate::accelerator::Factory>,
) -> Result<(), String> {
    optimize_for(
        mesh,
        threshold,
        h,
        passes,
        surface_weight,
        &crate::workers::Workers::new(threads),
        accelerator,
        &crate::geometry::Legacy,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn optimize_for(
    mesh: &mut Mesh,
    threshold: f64,
    h: f64,
    passes: usize,
    surface_weight: f64,
    workers: &crate::workers::Workers,
    accelerator: Option<&dyn crate::accelerator::Factory>,
    geometry: &impl crate::geometry::Geometry,
) -> Result<(), String> {
    if passes == 0 {
        return Ok(());
    }
    geometry.check()?;
    let mut cpu_profile = crate::profile::Profile::new("optimizer");
    cpu_profile.count("passes", passes);
    let threads = workers.limit;
    cpu_profile.count("threads", threads);
    let profiling = accelerator.is_some() && std::env::var_os("MESHER_GPU_PROFILE").is_some();
    let stage_start = std::time::Instant::now();
    let mut proposal_seconds = 0.;
    let mut acceptance_seconds = 0.;
    let mut apply_seconds = 0.;
    let mut groups: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
    for (i, &p) in mesh.points.iter().enumerate() {
        groups.entry(geometry.rank(p)).or_default().push(i);
    }
    cpu_profile.mark("periodic_groups");
    let mut incident = vec![Vec::new(); mesh.points.len()];
    for (i, t) in mesh.tets.iter().enumerate() {
        for &v in t {
            incident[v].push(i);
        }
    }
    cpu_profile.mark("tetrahedron_incidence");
    let mut surface_incident = vec![Vec::new(); mesh.points.len()];
    if surface_weight > 0. {
        for f in &mesh.surface {
            if geometry.cap(f.map(|i| mesh.points[i])) {
                continue;
            }
            for &v in f {
                surface_incident[v].push(*f);
            }
        }
    }
    cpu_profile.mark("surface_incidence");
    let groups: Vec<_> = groups
        .into_values()
        .map(|members| {
            let mut cells: Vec<_> = members
                .iter()
                .flat_map(|&i| incident[i].iter().copied())
                .collect();
            cells.sort_unstable();
            cells.dedup();
            let mut faces: Vec<_> = members
                .iter()
                .flat_map(|&i| surface_incident[i].iter().copied())
                .collect();
            faces.sort_unstable();
            faces.dedup();
            (members, cells, faces)
        })
        .collect();
    cpu_profile.mark("group_adjacency");
    let apply = |mesh: &mut Mesh, group: &Group, delta: Point| {
        for &i in &group.0 {
            for (a, &d) in delta.iter().enumerate() {
                mesh.points[i][a] += d;
            }
        }
    };
    if threads == 0 && accelerator.is_none() {
        for pass in 0..passes {
            for (index, group) in groups.iter().enumerate() {
                if index % 128 == 0 {
                    geometry.check()?;
                }
                let delta = if geometry.batched() {
                    batch::proposals(
                        mesh,
                        &[group],
                        &incident,
                        threshold,
                        h,
                        pass,
                        surface_weight,
                        geometry,
                    )?[0]
                } else {
                    proposal(
                        mesh,
                        group,
                        &incident,
                        threshold,
                        h,
                        pass,
                        surface_weight,
                        geometry,
                    )
                };
                apply(mesh, group, delta);
            }
        }
        cpu_profile.mark("serial_iterations");
        return Ok(());
    }
    let pool = if geometry.batched() && accelerator.is_none() {
        None
    } else {
        workers.pool()?
    };
    cpu_profile.mark("thread_pool");
    let mut node_group = vec![0; mesh.points.len()];
    for (gi, g) in groups.iter().enumerate() {
        for &v in &g.0 {
            node_group[v] = gi;
        }
    }
    let mut assigned = vec![usize::MAX; groups.len()];
    let mut colors: Vec<Vec<usize>> = Vec::new();
    let mut used = Vec::new();
    for (gi, g) in groups.iter().enumerate() {
        used.resize(colors.len(), false);
        used.fill(false);
        for &ci in &g.1 {
            for &v in &mesh.tets[ci] {
                let color = assigned[node_group[v]];
                if color < used.len() {
                    used[color] = true;
                }
            }
        }
        let color = used.iter().position(|&v| !v).unwrap_or(colors.len());
        if color == colors.len() {
            colors.push(Vec::new());
        }
        colors[color].push(gi);
        assigned[gi] = color;
    }
    cpu_profile.mark("coloring");
    cpu_profile.count("colors", colors.len());
    let topology_seconds = stage_start.elapsed().as_secs_f64();
    let mut gpu = accelerator
        .map(|factory| factory.create(mesh, &groups, &incident, &node_group))
        .transpose()?;
    cpu_profile.mark("backend_setup");
    for pass in 0..passes {
        for color in &colors {
            geometry.check()?;
            let updates: Vec<_> = if let Some(engine) = gpu.as_mut() {
                let start = std::time::Instant::now();
                let device_acceptance = engine.device_acceptance();
                let candidates =
                    engine.proposals(mesh, color, threshold, h, surface_weight, pass)?;
                if candidates.len() != color.len()
                    || candidates.iter().flatten().any(|v| !v.is_finite())
                {
                    return Err(
                        "accelerator returned invalid candidate dimensions or values".into(),
                    );
                }
                proposal_seconds += start.elapsed().as_secs_f64();
                let start = std::time::Instant::now();
                let accepted = if device_acceptance {
                    candidates
                } else if let Some(pool) = &pool {
                    pool.install(|| {
                        color
                            .par_iter()
                            .zip(candidates.par_iter())
                            .map(|(&gi, &delta)| {
                                accept_gpu(
                                    mesh,
                                    &groups[gi],
                                    threshold,
                                    h,
                                    surface_weight,
                                    delta,
                                    geometry,
                                )
                            })
                            .collect()
                    })
                } else {
                    color
                        .iter()
                        .zip(candidates.iter())
                        .map(|(&gi, &delta)| {
                            accept_gpu(
                                mesh,
                                &groups[gi],
                                threshold,
                                h,
                                surface_weight,
                                delta,
                                geometry,
                            )
                        })
                        .collect()
                };
                acceptance_seconds += start.elapsed().as_secs_f64();
                accepted
            } else if geometry.batched() {
                let mut updates = Vec::with_capacity(color.len());
                for chunk in color.chunks(128) {
                    let selected: Vec<_> = chunk.iter().map(|&i| &groups[i]).collect();
                    updates.extend(batch::proposals(
                        mesh,
                        &selected,
                        &incident,
                        threshold,
                        h,
                        pass,
                        surface_weight,
                        geometry,
                    )?);
                }
                updates
            } else if let Some(pool) = &pool {
                pool.install(|| {
                    color
                        .par_iter()
                        .map(|&gi| {
                            proposal(
                                mesh,
                                &groups[gi],
                                &incident,
                                threshold,
                                h,
                                pass,
                                surface_weight,
                                geometry,
                            )
                        })
                        .collect()
                })
            } else {
                color
                    .iter()
                    .map(|&gi| {
                        proposal(
                            mesh,
                            &groups[gi],
                            &incident,
                            threshold,
                            h,
                            pass,
                            surface_weight,
                            geometry,
                        )
                    })
                    .collect()
            };
            let apply_start = std::time::Instant::now();
            let mut changed_nodes = Vec::new();
            for (&gi, delta) in color.iter().zip(updates) {
                apply(mesh, &groups[gi], delta);
                if gpu.is_some() && delta != [0.; 3] {
                    changed_nodes.extend_from_slice(&groups[gi].0);
                }
            }
            if let Some(engine) = gpu.as_mut() {
                engine.synchronize_updates(mesh, &changed_nodes)?;
            }
            apply_seconds += apply_start.elapsed().as_secs_f64();
        }
    }
    cpu_profile.mark("colored_iterations");
    if profiling {
        eprintln!(
            "RUST_GPU_PROFILE {}",
            serde_json::json!({"topology_seconds":topology_seconds,"proposal_seconds":proposal_seconds,"acceptance_seconds":acceptance_seconds,"apply_seconds":apply_seconds,"stage_seconds":stage_start.elapsed().as_secs_f64()})
        );
    }
    Ok(())
}
fn accept_gpu(
    mesh: &Mesh,
    group: &Group,
    threshold: f64,
    h: f64,
    weight: f64,
    delta: Point,
    geometry: &impl crate::geometry::Geometry,
) -> Point {
    if !delta.iter().all(|v| v.is_finite()) || delta == [0.; 3] {
        return [0.; 3];
    }
    let origin = mesh.points[group.0[0]];
    let value = geometry.value(origin);
    let level = projection_level(value, !group.2.is_empty(), threshold, geometry);
    let Some(candidate) = project(
        std::array::from_fn(|a| origin[a] + delta[a]),
        origin,
        level,
        geometry,
    ) else {
        return [0.; 3];
    };
    let (old_min, old_cost) = evaluate(mesh, group, threshold, h, weight, origin, geometry);
    let (new_min, new_cost) = evaluate(mesh, group, threshold, h, weight, candidate, geometry);
    if new_min >= old_min.min(0.65_f64.powi(3)) - 1e-12
        && new_cost < old_cost
        && batch::surface_moves(mesh, &[(group, candidate)], threshold, geometry)
            .is_ok_and(|accepted| accepted[0])
    {
        sub(candidate, origin)
    } else {
        [0.; 3]
    }
}

#[allow(clippy::too_many_arguments)]
fn proposal(
    mesh: &Mesh,
    group: &Group,
    incident: &[Vec<usize>],
    threshold: f64,
    h: f64,
    pass: usize,
    surface_weight: f64,
    geometry: &impl crate::geometry::Geometry,
) -> Point {
    let (members, _, faces) = group;
    let original = mesh.points[members[0]];
    let locked = geometry.locked(original);
    let (value, orig_grad) = geometry.value_and_gradient(original);
    let level = projection_level(value, !faces.is_empty(), threshold, geometry);
    let (old_min, old_cost, grad, cavity, face_cache) =
        prepare_cavity(mesh, group, threshold, h, surface_weight, geometry);
    if faces.is_empty() && old_min > 0.8_f64.powi(3) {
        return [0.; 3];
    }
    let mut best = original;
    let mut best_cost = old_cost;
    let mut best_centers_buf = [(0_f64, [0_f64; 3]); EDGE_SLOTS];
    let mut best_centers_len = 0usize;
    let mut trial_centers_buf = [(0_f64, [0_f64; 3]); EDGE_SLOTS];
    let floor = old_min.min(0.65_f64.powi(3));
    let mut try_candidate = |candidate: Point| -> bool {
        if let Some(p) = project(candidate, original, level, geometry) {
            let mut trial_len = 0usize;
            let (worst, cost) = evaluate_cavity_bounded(
                mesh,
                group,
                &cavity,
                &face_cache,
                threshold,
                h,
                surface_weight,
                p,
                floor - 1e-12,
                best_cost,
                &mut trial_centers_buf,
                &mut trial_len,
                geometry,
            );
            if worst >= floor - 1e-12 && cost < best_cost {
                best = p;
                best_cost = cost;
                if !faces.is_empty() && trial_len == faces.len() && trial_len <= EDGE_SLOTS {
                    best_centers_buf[..trial_len].copy_from_slice(&trial_centers_buf[..trial_len]);
                    best_centers_len = trial_len;
                } else {
                    best_centers_len = 0;
                }
                return true;
            }
        }
        false
    };
    // A projected Laplacian proposal often fixes the first large defects.
    let mut avg = [0.; 3];
    let mut count = 0;
    for &member in members {
        let shift = sub(mesh.points[member], original);
        for &ci in &incident[member] {
            for &j in &mesh.tets[ci] {
                if j != member {
                    for a in 0..3 {
                        avg[a] += mesh.points[j][a] - shift[a];
                    }
                    count += 1;
                }
            }
        }
    }
    if count > 0 {
        let inv = 1. / count as f64;
        let avg = avg.map(|x| x * inv);
        for weight in [0.5, 0.25] {
            try_candidate(std::array::from_fn(|a| {
                original[a] + weight * (avg[a] - original[a])
            }));
        }
    }
    // A tangent gradient freezes the surface penalty denominator and
    // linearizes projection. For quality-constrained walls, differentiate
    // the full projected objective to preserve the accepted geometry.
    let direction = if !faces.is_empty() && geometry.minimum_quality() > 0. {
        std::array::from_fn(|a| {
            if locked[a] {
                return 0.;
            }
            let probe = |sign: f64| {
                let mut pt = original;
                pt[a] += sign * (h * 0.002);
                project(pt, original, level, geometry).map_or(old_cost, |p| {
                    evaluate_cavity_bounded(
                        mesh,
                        group,
                        &cavity,
                        &face_cache,
                        threshold,
                        h,
                        surface_weight,
                        p,
                        0.,
                        f64::INFINITY,
                        &mut [(0., [0.; 3]); EDGE_SLOTS],
                        &mut 0,
                        geometry,
                    )
                    .1
                })
            };
            finite_difference(probe(-1.), probe(1.))
        })
    } else {
        let wall_normal = level.map(|_| orig_grad);
        let projected_grad = project_direction(grad, locked, wall_normal);
        if projected_grad.iter().all(|v| v.is_finite()) {
            [-projected_grad[0], -projected_grad[1], -projected_grad[2]]
        } else {
            [0.; 3]
        }
    };
    let length = norm(direction);
    if length > 1e-15 {
        let scale = if pass < 3 { 0.2 } else { 0.1 };
        let inv_len = 1. / length;
        for step in [scale, scale / 2., scale / 4., scale / 8.] {
            let factor = h * step * inv_len;
            try_candidate(std::array::from_fn(|a| original[a] + factor * direction[a]));
        }
    }
    if best == original && faces.is_empty() && old_min < 0.65_f64.powi(3) {
        best = improve_worst(mesh, group, threshold, h, geometry);
    }
    if best == original {
        return [0.; 3];
    }
    if faces.is_empty() {
        return sub(best, original);
    }
    let cached_centers =
        (best_centers_len == faces.len()).then_some(&best_centers_buf[..best_centers_len]);
    if surface_move_scalar(mesh, group, best, cached_centers, threshold, geometry) {
        sub(best, original)
    } else {
        [0.; 3]
    }
}

/// Fast zero-allocation scalar `surface_moves` check for a single moved wall group.
/// Reuses the winning candidate's face centroid `(vc, gc)` when available and
/// deduplicates shared moved edge midpoints across incident faces.
fn surface_move_scalar(
    mesh: &Mesh,
    group: &Group,
    candidate: Point,
    cached_centers: Option<&[(f64, Point)]>,
    threshold: f64,
    g: &impl crate::geometry::Geometry,
) -> bool {
    let Some(tolerance) = g.geometry_tolerance() else {
        return true;
    };
    let delta = sub(candidate, mesh.points[group.0[0]]);
    if delta == [0.; 3] || group.2.is_empty() {
        return true;
    }
    let guard_orientation =
        g.minimum_quality() > 0. && g.constraints().is_none() && g.halfspaces().is_none();
    let band = g.band();
    let point_err = |v: f64, gr: Point| -> f64 {
        let residual = if band { v.abs() - threshold } else { v };
        if residual == 0. {
            0.
        } else {
            residual.abs() / norm(gr)
        }
    };
    let mut edge_keys = [[0usize; 2]; EDGE_SLOTS];
    let mut edge_errs = [0_f64; EDGE_SLOTS];
    let mut edge_used = 0usize;
    let mut eval_edge = |u: usize, v: usize, p_u: Point, p_v: Point| -> f64 {
        let key = [u.min(v), u.max(v)];
        if let Some(slot) = edge_keys[..edge_used].iter().position(|&e| e == key) {
            return edge_errs[slot];
        }
        let mid: Point = std::array::from_fn(|a| (p_u[a] + p_v[a]) * 0.5);
        let (val, gr) = g.value_and_gradient(mid);
        let err = point_err(val, gr);
        if edge_used < EDGE_SLOTS {
            edge_keys[edge_used] = key;
            edge_errs[edge_used] = err;
            edge_used += 1;
        }
        err
    };
    for (fi, f) in group.2.iter().enumerate() {
        let old = f.map(|i| mesh.points[i]);
        let moved = [
            group_contains(&group.0, f[0]),
            group_contains(&group.0, f[1]),
            group_contains(&group.0, f[2]),
        ];
        let new = [
            if moved[0] {
                std::array::from_fn(|a| old[0][a] + delta[a])
            } else {
                old[0]
            },
            if moved[1] {
                std::array::from_fn(|a| old[1][a] + delta[a])
            } else {
                old[1]
            },
            if moved[2] {
                std::array::from_fn(|a| old[2][a] + delta[a])
            } else {
                old[2]
            },
        ];
        let (vc, gc) = if let Some(cached) = cached_centers.and_then(|c| c.get(fi)) {
            *cached
        } else {
            let center: Point = std::array::from_fn(|a| (new[0][a] + new[1][a] + new[2][a]) / 3.);
            g.value_and_gradient(center)
        };
        if guard_orientation {
            let new_n = cross(sub(new[1], new[0]), sub(new[2], new[0]));
            if !crate::geometry::faces_outward(new_n, gc, band && vc < 0.) {
                let old_n = cross(sub(old[1], old[0]), sub(old[2], old[0]));
                let oc: Point = std::array::from_fn(|a| (old[0][a] + old[1][a] + old[2][a]) / 3.);
                let (ov, ogr) = g.value_and_gradient(oc);
                if crate::geometry::faces_outward(old_n, ogr, band && ov < 0.) {
                    return false;
                }
            }
        }
        let mut new_err = point_err(vc, gc);
        for (a, b) in [(0usize, 1usize), (1, 2), (2, 0)] {
            if moved[a] || moved[b] {
                new_err = new_err.max(eval_edge(f[a], f[b], new[a], new[b]));
            }
        }
        if !new_err.is_finite() {
            return false;
        }
        if new_err > tolerance {
            // Compare against the face's old maximum error across all 4 samples.
            let oc: Point = std::array::from_fn(|a| (old[0][a] + old[1][a] + old[2][a]) / 3.);
            let (ov, ogr) = g.value_and_gradient(oc);
            let mut old_err = point_err(ov, ogr);
            for (a, b) in [(0usize, 1usize), (1, 2), (2, 0)] {
                let mid: Point = std::array::from_fn(|k| (old[a][k] + old[b][k]) * 0.5);
                let (mv, mgr) = g.value_and_gradient(mid);
                let err = point_err(mv, mgr);
                if !(moved[a] || moved[b]) {
                    new_err = new_err.max(err);
                }
                old_err = old_err.max(err);
            }
            if !new_err.is_finite() || new_err > tolerance.max(old_err) {
                return false;
            }
        }
    }
    true
}

/// The smooth cavity penalty can stall at a poor element's quality guard.
/// Search the minimum quality itself at stalled interior vertices. Keeping
/// implicit wall vertices fixed avoids trading boundary accuracy for shape.
pub(super) fn improve_worst(
    mesh: &Mesh,
    group: &Group,
    threshold: f64,
    h: f64,
    geometry: &impl crate::geometry::Geometry,
) -> Point {
    let original = mesh.points[group.0[0]];
    let level = projection_level(
        geometry.value(original),
        !group.2.is_empty(),
        threshold,
        geometry,
    );
    let det_min = h * h * h * 1e-8;
    let quality = |candidate| {
        let delta = sub(candidate, original);
        group.1.iter().fold(1_f64, |worst, &ci| {
            let p = mesh.tets[ci].map(|i| {
                if group_contains(&group.0, i) {
                    std::array::from_fn(|a| mesh.points[i][a] + delta[a])
                } else {
                    mesh.points[i]
                }
            });
            let det = determinant(p);
            if det <= det_min {
                return 0.;
            }
            let l2 = tet_edge_l2(p);
            worst.min(432. * det * det / (l2 * l2 * l2))
        })
    };
    let old = quality(original);
    let direction: Point = std::array::from_fn(|a| {
        let mut lo = original;
        let mut hi = original;
        lo[a] -= h * 0.002;
        hi[a] += h * 0.002;
        project(hi, original, level, geometry).map_or(old, quality)
            - project(lo, original, level, geometry).map_or(old, quality)
    });
    let length = norm(direction);
    let mut best = original;
    let mut best_quality = old;
    if length > 1e-15 {
        let inv_len = 1. / length;
        for step in [0.2, 0.1, 0.05, 0.025, 0.0125] {
            let factor = h * step * inv_len;
            if let Some(p) = project(
                std::array::from_fn(|a| original[a] + factor * direction[a]),
                original,
                level,
                geometry,
            ) {
                let q = quality(p);
                if q > best_quality + 1e-12
                    && batch::surface_moves(mesh, &[(group, p)], threshold, geometry)
                        .is_ok_and(|accepted| accepted[0])
                {
                    best = p;
                    best_quality = q;
                }
            }
        }
    }
    best
}

/// Per-face cached invariant data from `original` for fast candidate evaluation:
/// `(unmoved_edge_mask, cached_unmoved_residual)`.
/// `unmoved_edge_mask`: 0 = edge (1,2), 1 = edge (2,0), 2 = edge (0,1), 3 = none.
#[derive(Clone, Copy)]
struct FaceCache {
    unmoved_edge: u8,
    unmoved_residual: f64,
}

// Assign shared incident edges a slot once per proposal. A trial then
// evaluates each moved midpoint on first use, in the original face order.
// Higher valence falls back to evaluating the remaining edges directly.
const EDGE_SLOTS: usize = 32;
struct TrialFace {
    fixed: FaceCache,
    slots: [usize; 3],
    base: [Point; 3],
    moved_mask: u8,
}

pub(super) enum CavityCell {
    /// Exact affine/quadratic form when exactly one tet corner moves by `delta`.
    Single {
        det0: f64,
        det_grad: Point,
        l2_0: f64,
        l2_grad: Point,
    },
    /// General fallback when multiple corners of a tet belong to the moving group.
    General { ci: usize },
}

#[allow(clippy::type_complexity)]
fn prepare_cavity(
    mesh: &Mesh,
    group: &Group,
    threshold: f64,
    h: f64,
    surface_weight: f64,
    geometry: &impl crate::geometry::Geometry,
) -> (f64, f64, Point, Vec<CavityCell>, Vec<TrialFace>) {
    let (members, cells, faces) = group;
    let det_min = h * h * h * 1e-8;
    let mut worst = 1_f64;
    let mut cost = 0.;
    let mut grad = [0.; 3];
    let mut invalid = false;
    let mut cavity = Vec::with_capacity(cells.len());
    for &ci in cells {
        let tet = mesh.tets[ci];
        let p = tet.map(|i| mesh.points[i]);
        let det = determinant(p);
        let l2 = tet_edge_l2(p);
        if det <= det_min {
            invalid = true;
            worst = 0.;
            cost = f64::INFINITY;
            grad = [0.; 3];
        }
        let mut moving_count = 0usize;
        let mut last_gd = [0.; 3];
        let mut last_gl = [0.; 3];
        let (coeff_l, coeff_d) = if !invalid {
            let q = 432. * det * det / (l2 * l2 * l2);
            worst = worst.min(q);
            let c = 1. / (q * q);
            cost += c;
            (6. * c / l2, 4. * c / det)
        } else {
            (0., 0.)
        };
        for (k, &vi) in tet.iter().enumerate() {
            if group_contains(members, vi) {
                let gd = tet_det_grad(p, k);
                let gl = tet_l2_grad(p, k);
                if !invalid {
                    for a in 0..3 {
                        grad[a] += coeff_l * gl[a] - coeff_d * gd[a];
                    }
                }
                moving_count += 1;
                last_gd = gd;
                last_gl = gl;
            }
        }
        if moving_count == 1 && (faces.is_empty() || geometry.minimum_quality() == 0.) {
            cavity.push(CavityCell::Single {
                det0: det,
                det_grad: last_gd,
                l2_0: l2,
                l2_grad: last_gl,
            });
        } else {
            cavity.push(CavityCell::General { ci });
        }
    }
    let mut cache = Vec::new();
    if surface_weight > 0. && !faces.is_empty() {
        cache.reserve(faces.len());
        let mut keys = [[0; 2]; EDGE_SLOTS];
        let mut used = 0;
        let mut edge_vals = [(0., [0.; 3]); EDGE_SLOTS];
        let band = geometry.band();
        let denom_scale = h * h * 0.3 / geometry.optimizer_length();
        for f in faces {
            let p = f.map(|i| mesh.points[i]);
            let m0 = group_contains(members, f[0]);
            let m1 = group_contains(members, f[1]);
            let m2 = group_contains(members, f[2]);
            let moved_mask = u8::from(m0) | (u8::from(m1) << 1) | (u8::from(m2) << 2);
            let k_moved = f64::from(moved_mask.count_ones());
            let unmoved_edge = if m0 && !m1 && !m2 {
                0
            } else if m1 && !m0 && !m2 {
                1
            } else if m2 && !m0 && !m1 {
                2
            } else {
                3
            };
            let mut unmoved_residual = 0.;
            let mut slots = [EDGE_SLOTS; 3];
            if invalid {
                for (a, b, tag) in [(0usize, 1usize, 2usize), (1, 2, 0), (2, 0, 1)] {
                    let key = [f[a].min(f[b]), f[a].max(f[b])];
                    if tag == unmoved_edge {
                        let mid = std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5);
                        let v = geometry.value(mid);
                        unmoved_residual = if band { v.abs() - threshold } else { v };
                    } else if let Some(slot) = keys[..used].iter().position(|&e| e == key) {
                        slots[tag] = slot;
                    } else if used < EDGE_SLOTS {
                        slots[tag] = used;
                        keys[used] = key;
                        used += 1;
                    }
                }
            } else {
                let center: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
                let (vc, gc) = geometry.value_and_gradient(center);
                let inv_denom = 1. / (norm(gc) * denom_scale);
                let res_c = if band { vc.abs() - threshold } else { vc };
                let err_c = res_c * inv_denom;
                cost += surface_weight * err_c * err_c;
                if k_moved > 0. {
                    let sign_c = if band { vc.signum() } else { 1. };
                    let coeff_c = 2. * surface_weight * err_c * inv_denom * sign_c * (k_moved / 3.);
                    for a in 0..3 {
                        grad[a] += coeff_c * gc[a];
                    }
                }
                for (a, b, tag) in [(0usize, 1usize, 2usize), (1, 2, 0), (2, 0, 1)] {
                    let key = [f[a].min(f[b]), f[a].max(f[b])];
                    let residual = if tag == unmoved_edge {
                        let mid = std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5);
                        let v = geometry.value(mid);
                        unmoved_residual = if band { v.abs() - threshold } else { v };
                        unmoved_residual
                    } else {
                        let (v, gm) =
                            if let Some(slot) = keys[..used].iter().position(|&e| e == key) {
                                slots[tag] = slot;
                                edge_vals[slot]
                            } else {
                                let mid = std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5);
                                let vg = geometry.value_and_gradient(mid);
                                if used < EDGE_SLOTS {
                                    slots[tag] = used;
                                    keys[used] = key;
                                    edge_vals[used] = vg;
                                    used += 1;
                                }
                                vg
                            };
                        let res = if band { v.abs() - threshold } else { v };
                        let e_moved = f64::from(
                            u8::from((moved_mask >> a) & 1 != 0)
                                + u8::from((moved_mask >> b) & 1 != 0),
                        );
                        if e_moved > 0. {
                            let sign_m = if band { v.signum() } else { 1. };
                            let coeff_m = 2.
                                * surface_weight
                                * (res * inv_denom)
                                * inv_denom
                                * sign_m
                                * (e_moved * 0.5);
                            for axis in 0..3 {
                                grad[axis] += coeff_m * gm[axis];
                            }
                        }
                        res
                    };
                    let err = residual * inv_denom;
                    cost += surface_weight * err * err;
                }
            }
            cache.push(TrialFace {
                fixed: FaceCache {
                    unmoved_edge: unmoved_edge as u8,
                    unmoved_residual,
                },
                slots,
                base: p,
                moved_mask,
            });
        }
    }
    (worst, cost, grad, cavity, cache)
}

#[allow(clippy::too_many_arguments)]
fn evaluate_cavity_bounded(
    mesh: &Mesh,
    group: &Group,
    cavity: &[CavityCell],
    face_cache: &[TrialFace],
    threshold: f64,
    h: f64,
    surface_weight: f64,
    candidate: Point,
    min_floor: f64,
    cost_cap: f64,
    out_centers: &mut [(f64, Point); EDGE_SLOTS],
    out_centers_len: &mut usize,
    geometry: &impl crate::geometry::Geometry,
) -> (f64, f64) {
    let (members, _, faces) = group;
    let original = mesh.points[members[0]];
    let delta = sub(candidate, original);
    let d2 = dot(delta, delta);
    let det_min = h * h * h * 1e-8;
    let mut worst = 1_f64;
    let mut cost = 0.;
    for cell in cavity {
        let (det, l2) = match *cell {
            CavityCell::Single {
                det0,
                det_grad,
                l2_0,
                l2_grad,
            } => (
                det0 + dot(delta, det_grad),
                l2_0 + dot(delta, l2_grad) + 3. * d2,
            ),
            CavityCell::General { ci } => {
                let p = mesh.tets[ci].map(|i| {
                    if group_contains(members, i) {
                        std::array::from_fn(|a| mesh.points[i][a] + delta[a])
                    } else {
                        mesh.points[i]
                    }
                });
                (determinant(p), tet_edge_l2(p))
            }
        };
        if det <= det_min {
            return (0., f64::INFINITY);
        }
        // Squared MMG quality avoids fractional powers in the hot loop.
        let q = 432. * det * det / (l2 * l2 * l2);
        worst = worst.min(q);
        if worst < min_floor {
            return (worst, f64::INFINITY);
        }
        cost += 1. / (q * q);
        if cost >= cost_cap {
            return (worst, cost);
        }
    }
    if surface_weight > 0. && !faces.is_empty() {
        let band = geometry.band();
        let denom_scale = h * h * 0.3 / geometry.optimizer_length();
        let mut residuals = [None; EDGE_SLOTS];
        for fc in face_cache {
            let p = [
                if fc.moved_mask & 1 != 0 {
                    std::array::from_fn(|a| fc.base[0][a] + delta[a])
                } else {
                    fc.base[0]
                },
                if fc.moved_mask & 2 != 0 {
                    std::array::from_fn(|a| fc.base[1][a] + delta[a])
                } else {
                    fc.base[1]
                },
                if fc.moved_mask & 4 != 0 {
                    std::array::from_fn(|a| fc.base[2][a] + delta[a])
                } else {
                    fc.base[2]
                },
            ];
            let center: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
            let (vc, gc) = geometry.value_and_gradient(center);
            if *out_centers_len < EDGE_SLOTS {
                out_centers[*out_centers_len] = (vc, gc);
                *out_centers_len += 1;
            }
            let inv_denom = 1. / (norm(gc) * denom_scale);
            let res_c = if band { vc.abs() - threshold } else { vc };
            let err_c = res_c * inv_denom;
            cost += surface_weight * err_c * err_c;
            if cost >= cost_cap {
                return (worst, cost);
            }
            let edges = [
                (0usize, 1usize, 2u8),
                (1usize, 2usize, 0u8),
                (2usize, 0usize, 1u8),
            ];
            for (a, b, tag) in edges {
                let res = if fc.fixed.unmoved_edge == tag {
                    fc.fixed.unmoved_residual
                } else {
                    let eval = || {
                        let mid = std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5);
                        geometry.residual(mid, threshold)
                    };
                    match residuals.get_mut(fc.slots[usize::from(tag)]) {
                        Some(slot) => *slot.get_or_insert_with(eval),
                        None => eval(),
                    }
                };
                let err = res * inv_denom;
                cost += surface_weight * err * err;
            }
            if cost >= cost_cap {
                return (worst, cost);
            }
        }
    }
    (worst, cost)
}

#[cfg(test)]
fn evaluate_with_grad(
    mesh: &Mesh,
    group: &Group,
    threshold: f64,
    h: f64,
    surface_weight: f64,
    geometry: &impl crate::geometry::Geometry,
) -> (f64, f64, Point, Vec<TrialFace>) {
    let (worst, cost, grad, _, cache) =
        prepare_cavity(mesh, group, threshold, h, surface_weight, geometry);
    (worst, cost, grad, cache)
}

#[allow(clippy::too_many_arguments)]
fn evaluate_bounded(
    mesh: &Mesh,
    group: &Group,
    threshold: f64,
    h: f64,
    surface_weight: f64,
    candidate: Point,
    min_floor: f64,
    cost_cap: f64,
    face_cache: Option<&[TrialFace]>,
    geometry: &impl crate::geometry::Geometry,
) -> (f64, f64) {
    let (members, cells, faces) = group;
    let original = mesh.points[members[0]];
    let delta = sub(candidate, original);
    let det_min = h * h * h * 1e-8;
    let mut worst = 1_f64;
    let mut cost = 0.;
    for &ci in cells {
        let p = mesh.tets[ci].map(|i| {
            if group_contains(members, i) {
                std::array::from_fn(|a| mesh.points[i][a] + delta[a])
            } else {
                mesh.points[i]
            }
        });
        let det = determinant(p);
        if det <= det_min {
            return (0., f64::INFINITY);
        }
        let l2 = tet_edge_l2(p);
        // Squared MMG quality avoids fractional powers in the hot loop.
        let q = 432. * det * det / (l2 * l2 * l2);
        worst = worst.min(q);
        if worst < min_floor {
            return (worst, f64::INFINITY);
        }
        cost += 1. / (q * q);
        if cost >= cost_cap {
            return (worst, cost);
        }
    }
    if surface_weight > 0. && !faces.is_empty() {
        let band = geometry.band();
        let denom_scale = h * h * 0.3 / geometry.optimizer_length();
        let mut residuals = [None; EDGE_SLOTS];
        for (fi, f) in faces.iter().enumerate() {
            let p = f.map(|i| {
                if group_contains(members, i) {
                    std::array::from_fn(|a| mesh.points[i][a] + delta[a])
                } else {
                    mesh.points[i]
                }
            });
            let center: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
            if let Some(fc) = face_cache.and_then(|c| c.get(fi)) {
                let (vc, gc) = geometry.value_and_gradient(center);
                let inv_denom = 1. / (norm(gc) * denom_scale);
                let res_c = if band { vc.abs() - threshold } else { vc };
                let err_c = res_c * inv_denom;
                cost += surface_weight * err_c * err_c;
                let edges = [
                    (0usize, 1usize, 2u8),
                    (1usize, 2usize, 0u8),
                    (2usize, 0usize, 1u8),
                ];
                for (a, b, tag) in edges {
                    let res = if fc.fixed.unmoved_edge == tag {
                        fc.fixed.unmoved_residual
                    } else {
                        let eval = || {
                            let mid = std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5);
                            geometry.residual(mid, threshold)
                        };
                        match residuals.get_mut(fc.slots[usize::from(tag)]) {
                            Some(slot) => *slot.get_or_insert_with(eval),
                            None => eval(),
                        }
                    };
                    let err = res * inv_denom;
                    cost += surface_weight * err * err;
                }
            } else {
                let (vc, gc) = geometry.value_and_gradient(center);
                let inv_denom = 1. / (norm(gc) * denom_scale);
                let res_c = if band { vc.abs() - threshold } else { vc };
                let err_c = res_c * inv_denom;
                cost += surface_weight * err_c * err_c;
                for sample in [
                    std::array::from_fn(|a| (p[0][a] + p[1][a]) * 0.5),
                    std::array::from_fn(|a| (p[1][a] + p[2][a]) * 0.5),
                    std::array::from_fn(|a| (p[2][a] + p[0][a]) * 0.5),
                ] {
                    let error = geometry.residual(sample, threshold) * inv_denom;
                    cost += surface_weight * error * error;
                }
            }
            if cost >= cost_cap {
                return (worst, cost);
            }
        }
    }
    (worst, cost)
}

fn evaluate(
    mesh: &Mesh,
    group: &Group,
    threshold: f64,
    h: f64,
    surface_weight: f64,
    candidate: Point,
    geometry: &impl crate::geometry::Geometry,
) -> (f64, f64) {
    evaluate_bounded(
        mesh,
        group,
        threshold,
        h,
        surface_weight,
        candidate,
        0.,
        f64::INFINITY,
        None,
        geometry,
    )
}

#[cfg(test)]
mod gpu_acceptance_tests {
    use super::*;

    struct SlantedPlane {
        batched: bool,
    }

    impl crate::geometry::Geometry for SlantedPlane {
        fn value(&self, point: Point) -> f64 {
            point.iter().sum::<f64>() - 1.
        }
        fn gradient(&self, _point: Point) -> Point {
            [1.; 3]
        }
        fn bounds(&self) -> [Point; 2] {
            [[0.; 3], [2.; 3]]
        }
        fn rank(&self, point: Point) -> [i64; 3] {
            point.map(|coordinate| (coordinate * 1e11).round() as i64)
        }
        fn band(&self) -> bool {
            false
        }
        fn batched(&self) -> bool {
            self.batched
        }
    }

    #[test]
    fn cached_wall_cost_matches_direct_evaluation_beyond_slot_capacity() {
        let geometry = SlantedPlane { batched: false };
        let n = EDGE_SLOTS + 8;
        let mut points = vec![[0.5; 3]];
        for i in 0..n {
            let (s, c) = (std::f64::consts::TAU * i as f64 / n as f64).sin_cos();
            points.push([0.5 + 0.3 * c, 0.5 + 0.3 * s, 0.2]);
        }
        let mesh = Mesh {
            points,
            tets: vec![],
            surface: vec![],
        };
        let faces = (0..n).map(|i| [0, i + 1, 1 + (i + 1) % n]).collect();
        let group = (vec![0], vec![], faces);
        let (_, initial, _, cache) = evaluate_with_grad(&mesh, &group, 0., 1., 3., &geometry);
        for p in [mesh.points[0], [0.2, 0.3, 0.4], [0.7, 0.4, 0.3]] {
            let direct = evaluate(&mesh, &group, 0., 1., 3., p, &geometry);
            if p == mesh.points[0] {
                assert_eq!(initial.to_bits(), direct.1.to_bits());
            }
            let trial = evaluate_bounded(
                &mesh,
                &group,
                0.,
                1.,
                3.,
                p,
                0.,
                f64::INFINITY,
                Some(&cache),
                &geometry,
            );
            assert_eq!(trial.1.to_bits(), direct.1.to_bits());
        }
    }
    #[test]
    fn off_field_wall_vertex_keeps_its_boundary_constraint() {
        use crate::geometry::Geometry;

        for batched in [false, true] {
            let tetrahedra = vec![[3, 0, 1, 2]];
            let surface = crate::boundary(&tetrahedra).unwrap();
            let mut mesh = Mesh {
                points: vec![[1.02, 0., 0.], [0., 1., 0.], [0., 0., 1.], [0.; 3]],
                tets: tetrahedra,
                surface,
            };
            let geometry = SlantedPlane { batched };
            let group = (vec![0], vec![0], vec![[0, 1, 2]]);
            let delta = accept_gpu(&mesh, &group, 0., 1., 3., [-0.025, 0., 0.], &geometry);
            assert!((mesh.points[0][0] + delta[0] - 1.).abs() < 1e-12);
            optimize_for(
                &mut mesh,
                0.,
                1.,
                1,
                3.,
                &crate::workers::Workers::new(1),
                None,
                &geometry,
            )
            .unwrap();
            assert!(
                geometry.value(mesh.points[0]).abs() < 1e-12,
                "batched={batched}: wall vertex moved to {:?}",
                mesh.points[0]
            );
        }
    }

    #[test]
    fn rejects_nonfinite_outside_and_inverting_gpu_moves() {
        let mesh = Mesh {
            points: vec![
                [0.2, 0.2, 0.2],
                [0.8, 0.2, 0.2],
                [0.2, 0.8, 0.2],
                [0.2, 0.2, 0.8],
            ],
            tets: vec![[0, 1, 2, 3]],
            surface: vec![],
        };
        let group = (vec![0], vec![0], vec![]);
        assert!(determinant(mesh.tets[0].map(|i| mesh.points[i])) > 0.);
        for delta in [[f64::NAN, 0., 0.], [-2., 0., 0.], [0.6, 0.6, 0.6]] {
            assert_eq!(
                accept_gpu(&mesh, &group, 0.5, 0.6, 0., delta, &crate::geometry::Legacy),
                [0.; 3]
            );
        }
    }
}
