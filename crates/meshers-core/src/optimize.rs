//! Local vertex optimization, with translated boundary nodes moved as one group.
#[path = "optimize_batch.rs"]
mod batch;
use crate::accelerator::Group;
use crate::{Mesh, Point, cross, determinant, dot, norm, sub};
use rayon::prelude::*;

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
    // Sort equal ranks by vertex ID too: the first member anchors the move.
    let mut ranked: Vec<_> = mesh
        .points
        .iter()
        .enumerate()
        .map(|(i, &p)| (geometry.rank(p), i))
        .collect();
    ranked.sort_unstable();
    cpu_profile.mark("periodic_groups");
    let mut counts = vec![0; mesh.points.len()];
    for tet in &mesh.tets {
        for &v in tet {
            counts[v] += 1;
        }
    }
    let mut incident: Vec<_> = counts.into_iter().map(Vec::with_capacity).collect();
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
    // Singletons visit their cells in the original incidence order. Only
    // batch/accelerator clients and periodic groups need separate node lists.
    let reuse_incidence = accelerator.is_none() && !geometry.batched();
    let groups: Vec<_> = ranked
        .chunk_by(|a, b| a.0 == b.0)
        .map(|chunk| {
            let members: Vec<_> = chunk.iter().map(|&(_, i)| i).collect();
            // The incident cells of a single vertex are already in mesh order.
            let mut cells = if reuse_incidence && members.len() == 1 {
                std::mem::take(&mut incident[members[0]])
            } else {
                incident[members[0]].clone()
            };
            let mut faces = std::mem::take(&mut surface_incident[members[0]]);
            if members.len() > 1 {
                for &i in &members[1..] {
                    cells.extend_from_slice(&incident[i]);
                    faces.append(&mut surface_incident[i]);
                }
                cells.sort_unstable();
            }
            cells.dedup();
            faces.sort_unstable();
            faces.dedup();
            (members, cells, faces)
        })
        .collect();
    drop(ranked);
    drop(surface_incident);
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
    let mut assigned = vec![usize::MAX; mesh.points.len()];
    let mut colors: Vec<Vec<usize>> = Vec::new();
    let mut used = Vec::new();
    for (gi, g) in groups.iter().enumerate() {
        used.resize(colors.len(), false);
        used.fill(false);
        for &ci in &g.1 {
            for &v in &mesh.tets[ci] {
                let color = assigned[v];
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
        for &v in &g.0 {
            assigned[v] = color;
        }
    }
    cpu_profile.mark("coloring");
    cpu_profile.count("colors", colors.len());
    let topology_seconds = stage_start.elapsed().as_secs_f64();
    let mut gpu = accelerator
        .map(|factory| {
            for (gi, group) in groups.iter().enumerate() {
                for &v in &group.0 {
                    assigned[v] = gi;
                }
            }
            factory.create(mesh, &groups, &incident, &assigned)
        })
        .transpose()?;
    drop(assigned);
    let mut wall_search = geometry.wall_search(mesh, &groups)?;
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
            } else if let Some(search) = wall_search.as_mut() {
                let Some(pool) = pool else {
                    return Err("wall search requires at least two CPU workers".into());
                };
                hybrid_proposals(
                    mesh,
                    &groups,
                    &incident,
                    color,
                    threshold,
                    h,
                    pass,
                    surface_weight,
                    geometry,
                    pool,
                    search.as_mut(),
                )?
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

/// Run the independent interior and seam searches while the device works on
/// ordinary wall vertices. Apply all updates together in the original order.
#[allow(clippy::too_many_arguments)]
fn hybrid_proposals(
    mesh: &Mesh,
    groups: &[Group],
    incident: &[Vec<usize>],
    color: &[usize],
    threshold: f64,
    h: f64,
    pass: usize,
    weight: f64,
    geometry: &impl crate::geometry::Geometry,
    pool: &rayon::ThreadPool,
    search: &mut dyn crate::accelerator::WallSearch,
) -> Result<Vec<Point>, String> {
    let checked = search.device_acceptance();
    // A contiguous prefix keeps nearby vertices together on each processor.
    let split = (color.len() as f64 * search.interior_fraction()) as usize;
    let (device, local): (Vec<_>, Vec<_>) = (0..color.len()).partition(|&slot| {
        let group = &groups[color[slot]];
        group.0.len() == 1
            && ((checked && slot < split) || !group.2.is_empty())
            && !geometry.locked(mesh.points[group.0[0]]).contains(&true)
    });
    let ids: Vec<_> = device.iter().map(|&slot| color[slot]).collect();
    let mut updates = vec![[0.; 3]; color.len()];
    let candidates = pool.in_place_scope(|scope| {
        scope.spawn(|_| {
            let moves: Vec<_> = local
                .par_iter()
                .map(|&slot| {
                    proposal(
                        mesh,
                        &groups[color[slot]],
                        incident,
                        threshold,
                        h,
                        pass,
                        weight,
                        geometry,
                    )
                })
                .collect();
            for (&slot, delta) in local.iter().zip(moves) {
                updates[slot] = delta;
            }
        });
        if ids.is_empty() {
            Ok(Vec::new())
        } else {
            search.candidates(&mesh.points, &ids, h, weight, pass)
        }
    })?;
    if candidates.len() != device.len() {
        return Err("wall search returned an invalid point count".into());
    }
    if checked {
        for ((&slot, &id), p) in device.iter().zip(&ids).zip(candidates) {
            if !geometry.contains(p) || !p.iter().all(|v| v.is_finite()) {
                return Err("invalid device vertex position".into());
            }
            updates[slot] = sub(p, mesh.points[groups[id].0[0]]);
        }
        return Ok(updates);
    }
    let accepted: Result<Vec<_>, String> = pool.install(|| {
        ids.par_iter()
            .zip(&candidates)
            .map(|(&id, &p)| {
                let group = &groups[id];
                let origin = mesh.points[group.0[0]];
                if p == origin {
                    return Ok([0.; 3]);
                }
                let locked = geometry.locked(origin);
                if !geometry.contains(p)
                    || !p.iter().all(|v| v.is_finite())
                    || (0..3).any(|a| locked[a] && p[a] != origin[a])
                    || geometry.residual(p, threshold).abs() > 1e-11
                {
                    return Err("invalid projected wall point".into());
                }
                let (old_min, old_cost) =
                    evaluate(mesh, group, threshold, h, weight, origin, geometry);
                let (worst, cost) = evaluate(mesh, group, threshold, h, weight, p, geometry);
                if worst >= old_min.min(0.65_f64.powi(3)) - 1e-12
                    && cost < old_cost
                    && batch::surface_moves(mesh, &[(group, p)], threshold, geometry)?[0]
                {
                    Ok(sub(p, origin))
                } else {
                    Ok([0.; 3])
                }
            })
            .collect()
    });
    for (&slot, delta) in device.iter().zip(accepted?) {
        updates[slot] = delta;
    }
    Ok(updates)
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
    let value = geometry.value(original);
    let level = projection_level(value, !faces.is_empty(), threshold, geometry);
    let (old_min, old_cost, grad, face_cache) =
        evaluate_with_grad(mesh, group, threshold, h, surface_weight, geometry);
    if faces.is_empty() && old_min > 0.8_f64.powi(3) {
        return [0.; 3];
    }
    let mut best = original;
    let mut best_cost = old_cost;
    let floor = old_min.min(0.65_f64.powi(3));
    let mut try_candidate = |candidate: Point| -> bool {
        if let Some(p) = project(candidate, original, level, geometry) {
            let (worst, cost) = evaluate_bounded(
                mesh,
                group,
                threshold,
                h,
                surface_weight,
                p,
                floor - 1e-12,
                best_cost,
                Some(&face_cache),
                geometry,
            );
            if worst >= floor - 1e-12 && cost < best_cost {
                best = p;
                best_cost = cost;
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
        let cells = if members.len() == 1 {
            &group.1
        } else {
            &incident[member]
        };
        for &ci in cells {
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
    let direction = if faces.is_empty() {
        // Interior vertices have zero surface penalty and no wall curvature,
        // so the analytic tetrahedron quality gradient is exact.
        let wall_normal = level.map(|_| geometry.gradient(original));
        let projected_grad = project_direction(grad, locked, wall_normal);
        [-projected_grad[0], -projected_grad[1], -projected_grad[2]]
    } else {
        // Wall vertices differentiate the exact projected cost including
        // surface-gradient denominator variation and curved wall projection.
        std::array::from_fn(|a| {
            // Both finite differences project to the same point on a locked axis.
            if locked[a] {
                return 0.;
            }
            let mut lo = original;
            let mut hi = original;
            lo[a] -= h * 0.002;
            hi[a] += h * 0.002;
            let eval_probe = |pt| {
                project(pt, original, level, geometry).map_or(old_cost, |p| {
                    evaluate_bounded(
                        mesh,
                        group,
                        threshold,
                        h,
                        surface_weight,
                        p,
                        0.,
                        f64::INFINITY,
                        Some(&face_cache),
                        geometry,
                    )
                    .1
                })
            };
            let (clo, chi) = (eval_probe(lo), eval_probe(hi));
            if clo.is_finite() && chi.is_finite() {
                clo - chi
            } else {
                0.
            }
        })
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
    if batch::surface_moves(mesh, &[(group, best)], threshold, geometry)
        .is_ok_and(|accepted| accepted[0])
    {
        sub(best, original)
    } else {
        [0.; 3]
    }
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
}

fn evaluate_with_grad(
    mesh: &Mesh,
    group: &Group,
    threshold: f64,
    h: f64,
    surface_weight: f64,
    geometry: &impl crate::geometry::Geometry,
) -> (f64, f64, Point, Vec<TrialFace>) {
    let (members, cells, faces) = group;
    let det_min = h * h * h * 1e-8;
    let mut worst = 1_f64;
    let mut cost = 0.;
    let mut grad = [0.; 3];
    let need_grad = faces.is_empty();
    for &ci in cells {
        let tet = mesh.tets[ci];
        let p = tet.map(|i| mesh.points[i]);
        let det = determinant(p);
        if det <= det_min {
            return (0., f64::INFINITY, [0.; 3], Vec::new());
        }
        let l2 = tet_edge_l2(p);
        let q = 432. * det * det / (l2 * l2 * l2);
        worst = worst.min(q);
        let c = 1. / (q * q);
        cost += c;
        if need_grad {
            let coeff_l = 6. * c / l2;
            let coeff_d = 4. * c / det;
            for (k, &vi) in tet.iter().enumerate() {
                if group_contains(members, vi) {
                    let gd = tet_det_grad(p, k);
                    let gl = tet_l2_grad(p, k);
                    for a in 0..3 {
                        grad[a] += coeff_l * gl[a] - coeff_d * gd[a];
                    }
                }
            }
        }
    }
    let mut cache = Vec::new();
    if surface_weight > 0. && !faces.is_empty() {
        cache.reserve(faces.len());
        let mut keys = [[0; 2]; EDGE_SLOTS];
        let mut used = 0;
        let mut residuals = [0.; EDGE_SLOTS];
        let band = geometry.band();
        let denom_scale = h * h * 0.3 / geometry.optimizer_length();
        for f in faces {
            let p = f.map(|i| mesh.points[i]);
            let center: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
            let (vc, gc) = geometry.value_and_gradient(center);
            let inv_denom = 1. / (norm(gc) * denom_scale);
            let m0 = group_contains(members, f[0]);
            let m1 = group_contains(members, f[1]);
            let m2 = group_contains(members, f[2]);
            let unmoved_edge = if m0 && !m1 && !m2 {
                0
            } else if m1 && !m0 && !m2 {
                1
            } else if m2 && !m0 && !m1 {
                2
            } else {
                3
            };
            let res_c = if band { vc.abs() - threshold } else { vc };
            let err_c = res_c * inv_denom;
            cost += surface_weight * err_c * err_c;
            let mut unmoved_residual = 0.;
            let mut slots = [EDGE_SLOTS; 3];
            for (a, b, tag) in [(0usize, 1usize, 2usize), (1, 2, 0), (2, 0, 1)] {
                let key = [f[a].min(f[b]), f[a].max(f[b])];
                let eval = || {
                    let mid = std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5);
                    let v = geometry.value(mid);
                    if band { v.abs() - threshold } else { v }
                };
                let residual = if tag == unmoved_edge {
                    unmoved_residual = eval();
                    unmoved_residual
                } else if let Some(slot) = keys[..used].iter().position(|&e| e == key) {
                    slots[tag] = slot;
                    residuals[slot]
                } else {
                    let value = eval();
                    if used < EDGE_SLOTS {
                        slots[tag] = used;
                        keys[used] = key;
                        residuals[used] = value;
                        used += 1;
                    }
                    value
                };
                let err = residual * inv_denom;
                cost += surface_weight * err * err;
            }
            cache.push(TrialFace {
                fixed: FaceCache {
                    unmoved_edge: unmoved_edge as u8,
                    unmoved_residual,
                },
                slots,
            });
        }
    }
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
