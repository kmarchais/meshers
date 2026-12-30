//! Vector evaluation of independent proposals, preserving scalar candidate order.
use crate::{Mesh, Point, accelerator::Group, determinant, dot, geometry::Geometry, norm, sub};

fn project(
    points: &[Point],
    origins: &[Point],
    levels: &[Option<f64>],
    g: &impl Geometry,
) -> Result<Vec<Option<Point>>, String> {
    let mut result: Vec<_> = points
        .iter()
        .zip(origins)
        .map(|(&p, &o)| {
            Some(std::array::from_fn(|a| {
                if g.locked(o)[a] { o[a] } else { p[a] }
            }))
        })
        .collect();
    let mut active: Vec<_> = (0..points.len()).filter(|&i| levels[i].is_some()).collect();
    let mut converged = vec![false; points.len()];
    for _ in 0..8 {
        if active.is_empty() {
            break;
        }
        g.check()?;
        let samples: Vec<_> = active.iter().map(|&i| result[i].unwrap()).collect();
        let (values, gradients) = g.values_and_gradients(&samples);
        let mut next = Vec::with_capacity(active.len());
        for ((&i, &v), mut grad) in active.iter().zip(&values).zip(gradients) {
            let residual = v - levels[i].unwrap();
            if residual.abs() < 1e-13 {
                converged[i] = true;
                continue;
            }
            let locked = g.locked(origins[i]);
            for a in 0..3 {
                if locked[a] {
                    grad[a] = 0.;
                }
            }
            let g2 = dot(grad, grad);
            if g2 < 1e-16 {
                result[i] = None;
                continue;
            }
            let p = result[i].unwrap();
            result[i] = Some(std::array::from_fn(|a| p[a] - residual * grad[a] / g2));
            next.push(i);
        }
        active = next;
    }
    let ids: Vec<_> = (0..points.len())
        .filter(|&i| levels[i].is_some() && result[i].is_some() && !converged[i])
        .collect();
    if !ids.is_empty() {
        let samples: Vec<_> = ids.iter().map(|&i| result[i].unwrap()).collect();
        for (i, v) in ids.into_iter().zip(g.values(&samples)) {
            if (v - levels[i].unwrap()).abs() > 1e-11 {
                result[i] = None;
            }
        }
    }
    for p in &mut result {
        if p.is_some_and(|v| !g.contains(v)) {
            *p = None;
        }
    }
    g.check()?;
    Ok(result)
}

struct EvalQuery<'a> {
    group: &'a Group,
    candidate: Point,
    cavity: &'a [super::CavityCell],
    cache: &'a [super::FaceCache],
    floor: f64,
}

fn evaluate_cached(
    mesh: &Mesh,
    queries: &[EvalQuery<'_>],
    threshold: f64,
    h: f64,
    weight: f64,
    g: &impl Geometry,
) -> Result<Vec<(f64, f64)>, String> {
    let mut results = Vec::with_capacity(queries.len());
    let band = g.band();
    let det_min = h * h * h * 1e-8;
    for chunk in queries.chunks(128) {
        g.check()?;
        let mut current = Vec::with_capacity(chunk.len());
        let mut centers = Vec::new();
        let mut samples = Vec::new();
        let mut meta: Vec<(usize, super::FaceCache, [usize; 3])> = Vec::new();
        for (
            qi,
            &EvalQuery {
                group,
                candidate,
                cavity,
                cache,
                floor,
            },
        ) in chunk.iter().enumerate()
        {
            let (members, _, faces) = group;
            let delta = sub(candidate, mesh.points[members[0]]);
            let d2 = dot(delta, delta);
            let move_point = |i| {
                if super::group_contains(members, i) {
                    std::array::from_fn(|a| mesh.points[i][a] + delta[a])
                } else {
                    mesh.points[i]
                }
            };
            let mut worst = 1_f64;
            let mut cost = 0.;
            for cell in cavity {
                let (det, l2) = match *cell {
                    super::CavityCell::Single {
                        det0,
                        det_grad,
                        l2_0,
                        l2_grad,
                    } => (
                        det0 + dot(delta, det_grad),
                        l2_0 + dot(delta, l2_grad) + 3. * d2,
                    ),
                    super::CavityCell::General { ci } => {
                        let p = mesh.tets[ci].map(move_point);
                        (determinant(p), super::tet_edge_l2(p))
                    }
                };
                if det <= det_min {
                    worst = 0.;
                    cost = f64::INFINITY;
                    break;
                }
                let q = 432. * det * det / (l2 * l2 * l2);
                worst = worst.min(q);
                if worst < floor {
                    cost = f64::INFINITY;
                    break;
                }
                cost += 1. / (q * q);
            }
            current.push((worst, cost));
            if !cost.is_finite() || weight == 0. || faces.is_empty() {
                continue;
            }
            // Deduplicate shared moving edges within this candidate's wall star.
            let mut keys = [[0usize; 2]; super::EDGE_SLOTS];
            let mut slot_idx = [usize::MAX; super::EDGE_SLOTS];
            let mut used = 0usize;
            for (fi, f) in faces.iter().enumerate() {
                let fc = cache[fi];
                let p = f.map(move_point);
                let c: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
                centers.push(c);
                let edges = [
                    (0usize, 1usize, 2u8),
                    (1usize, 2usize, 0u8),
                    (2usize, 0usize, 1u8),
                ];
                let mut sample_refs = [usize::MAX; 3];
                for (slot_pos, (a, b, tag)) in edges.into_iter().enumerate() {
                    if fc.unmoved_edge != tag {
                        let key = [f[a].min(f[b]), f[a].max(f[b])];
                        let idx = if let Some(s) = keys[..used].iter().position(|&e| e == key) {
                            slot_idx[s]
                        } else {
                            let s_idx = samples.len();
                            samples.push(std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5));
                            if used < super::EDGE_SLOTS {
                                keys[used] = key;
                                slot_idx[used] = s_idx;
                                used += 1;
                            }
                            s_idx
                        };
                        sample_refs[slot_pos] = idx;
                    }
                }
                meta.push((qi, fc, sample_refs));
            }
        }
        if !centers.is_empty() {
            let denom_scale = h * h * 0.3 / g.optimizer_length();
            let (cvals, cgrads) = g.values_and_gradients(&centers);
            let values = if samples.is_empty() {
                Vec::new()
            } else {
                g.values(&samples)
            };
            for ((owner, fc, sample_refs), (vc, gc)) in
                meta.into_iter().zip(cvals.into_iter().zip(cgrads))
            {
                let inv_denom = 1. / (norm(gc) * denom_scale);
                let rc = if band { vc.abs() - threshold } else { vc };
                let ec = rc * inv_denom;
                current[owner].1 += weight * ec * ec;
                for (slot_pos, tag) in [2u8, 0u8, 1u8].into_iter().enumerate() {
                    let residual = if fc.unmoved_edge == tag {
                        fc.unmoved_residual
                    } else {
                        let v = values[sample_refs[slot_pos]];
                        if band { v.abs() - threshold } else { v }
                    };
                    let err = residual * inv_denom;
                    current[owner].1 += weight * err * err;
                }
            }
        }
        results.extend(current);
    }
    g.check()?;
    Ok(results)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn proposals(
    mesh: &Mesh,
    groups: &[&Group],
    incident: &[Vec<usize>],
    threshold: f64,
    h: f64,
    pass: usize,
    weight: f64,
    g: &impl Geometry,
) -> Result<Vec<Point>, String> {
    let origins: Vec<_> = groups.iter().map(|g| mesh.points[g.0[0]]).collect();
    let (values, origin_grads) = g.values_and_gradients(&origins);
    let levels: Vec<_> = values
        .into_iter()
        .zip(groups)
        .map(|(value, group)| super::projection_level(value, !group.2.is_empty(), threshold, g))
        .collect();
    let det_min = h * h * h * 1e-8;
    let band = g.band();
    let denom_scale = h * h * 0.3 / g.optimizer_length();
    let mut old = Vec::with_capacity(groups.len());
    let mut grads = vec![[0.; 3]; groups.len()];
    let mut cavities: Vec<Vec<super::CavityCell>> = Vec::with_capacity(groups.len());
    let mut face_caches: Vec<Vec<super::FaceCache>> = groups
        .iter()
        .map(|grp| Vec::with_capacity(grp.2.len()))
        .collect();
    let mut centers = Vec::new();
    let mut unmoved_mids = Vec::new();
    let mut moving_mids = Vec::new();
    struct FaceEvalMeta {
        gi: usize,
        invalid: bool,
        unmoved_edge: u8,
        k_moved: f64,
        /// Per edge slot `[2, 0, 1]`: `(is_unmoved, sample_idx, e_moved)`.
        edges: [(bool, usize, f64); 3],
    }
    let mut face_meta = Vec::new();
    for (gi, &group) in groups.iter().enumerate() {
        let (members, cells, faces) = group;
        let mut worst = 1_f64;
        let mut cost = 0.;
        let mut grad = [0.; 3];
        let mut invalid = false;
        let mut cavity = Vec::with_capacity(cells.len());
        for &ci in cells {
            let tet = mesh.tets[ci];
            let p = tet.map(|i| mesh.points[i]);
            let det = determinant(p);
            let l2 = super::tet_edge_l2(p);
            if det <= det_min {
                invalid = true;
                worst = 0.;
                cost = f64::INFINITY;
                grad = [0.; 3];
            }
            let (coeff_l, coeff_d) = if !invalid {
                let q = 432. * det * det / (l2 * l2 * l2);
                worst = worst.min(q);
                let c = 1. / (q * q);
                cost += c;
                (6. * c / l2, 4. * c / det)
            } else {
                (0., 0.)
            };
            let mut moving_count = 0usize;
            let mut last_gd = [0.; 3];
            let mut last_gl = [0.; 3];
            for (k, &vi) in tet.iter().enumerate() {
                if super::group_contains(members, vi) {
                    let gd = super::tet_det_grad(p, k);
                    let gl = super::tet_l2_grad(p, k);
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
            if moving_count == 1 && (faces.is_empty() || g.minimum_quality() == 0.) {
                cavity.push(super::CavityCell::Single {
                    det0: det,
                    det_grad: last_gd,
                    l2_0: l2,
                    l2_grad: last_gl,
                });
            } else {
                cavity.push(super::CavityCell::General { ci });
            }
        }
        old.push((worst, cost));
        grads[gi] = grad;
        cavities.push(cavity);
        if weight > 0. && !faces.is_empty() {
            let mut keys = [[0usize; 2]; super::EDGE_SLOTS];
            let mut slot_idx = [usize::MAX; super::EDGE_SLOTS];
            let mut used = 0usize;
            for f in faces {
                let p = f.map(|i| mesh.points[i]);
                let m0 = super::group_contains(members, f[0]);
                let m1 = super::group_contains(members, f[1]);
                let m2 = super::group_contains(members, f[2]);
                let moved = [m0, m1, m2];
                let k_moved = f64::from(u8::from(m0) + u8::from(m1) + u8::from(m2));
                let unmoved_edge = if m0 && !m1 && !m2 {
                    0u8
                } else if m1 && !m0 && !m2 {
                    1u8
                } else if m2 && !m0 && !m1 {
                    2u8
                } else {
                    3u8
                };
                if !invalid {
                    let c: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
                    centers.push(c);
                }
                let mut edges_info = [(false, usize::MAX, 0_f64); 3];
                for (pos, (a, b, tag)) in [(0usize, 1usize, 2u8), (1, 2, 0), (2, 0, 1)]
                    .into_iter()
                    .enumerate()
                {
                    let mid = std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5);
                    if tag == unmoved_edge {
                        let idx = unmoved_mids.len();
                        unmoved_mids.push(mid);
                        edges_info[pos] = (true, idx, 0.);
                    } else if !invalid {
                        let key = [f[a].min(f[b]), f[a].max(f[b])];
                        let idx = if let Some(s) = keys[..used].iter().position(|&e| e == key) {
                            slot_idx[s]
                        } else {
                            let s_idx = moving_mids.len();
                            moving_mids.push(mid);
                            if used < super::EDGE_SLOTS {
                                keys[used] = key;
                                slot_idx[used] = s_idx;
                                used += 1;
                            }
                            s_idx
                        };
                        let e_moved = f64::from(u8::from(moved[a]) + u8::from(moved[b]));
                        edges_info[pos] = (false, idx, e_moved);
                    }
                }
                face_meta.push(FaceEvalMeta {
                    gi,
                    invalid,
                    unmoved_edge,
                    k_moved,
                    edges: edges_info,
                });
            }
        }
    }
    if !face_meta.is_empty() {
        let (center_vals, center_grads) = if centers.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            g.values_and_gradients(&centers)
        };
        let unmoved_vals = if unmoved_mids.is_empty() {
            Vec::new()
        } else {
            g.values(&unmoved_mids)
        };
        let (moving_vals, moving_grads) = if moving_mids.is_empty() {
            (Vec::new(), Vec::new())
        } else {
            g.values_and_gradients(&moving_mids)
        };
        let mut center_iter = center_vals.into_iter().zip(center_grads);
        for fm in face_meta {
            if fm.invalid {
                let mut unmoved_residual = 0.;
                for (is_unmoved, idx, _) in fm.edges {
                    if is_unmoved {
                        let v = unmoved_vals[idx];
                        unmoved_residual = if band { v.abs() - threshold } else { v };
                    }
                }
                face_caches[fm.gi].push(super::FaceCache {
                    unmoved_edge: fm.unmoved_edge,
                    unmoved_residual,
                });
                continue;
            }
            let (vc, gc) = center_iter.next().unwrap();
            let inv_denom = 1. / (norm(gc) * denom_scale);
            let res_c = if band { vc.abs() - threshold } else { vc };
            let err_c = res_c * inv_denom;
            old[fm.gi].1 += weight * err_c * err_c;
            if fm.k_moved > 0. {
                let sign_c = if band { vc.signum() } else { 1. };
                let coeff_c = 2. * weight * err_c * inv_denom * sign_c * (fm.k_moved / 3.);
                for a in 0..3 {
                    grads[fm.gi][a] += coeff_c * gc[a];
                }
            }
            let mut unmoved_residual = 0.;
            for (is_unmoved, idx, e_moved) in fm.edges {
                let residual = if is_unmoved {
                    let v = unmoved_vals[idx];
                    unmoved_residual = if band { v.abs() - threshold } else { v };
                    unmoved_residual
                } else {
                    let v = moving_vals[idx];
                    let gm = moving_grads[idx];
                    let res = if band { v.abs() - threshold } else { v };
                    if e_moved > 0. {
                        let sign_m = if band { v.signum() } else { 1. };
                        let coeff_m =
                            2. * weight * (res * inv_denom) * inv_denom * sign_m * (e_moved * 0.5);
                        for axis in 0..3 {
                            grads[fm.gi][axis] += coeff_m * gm[axis];
                        }
                    }
                    res
                };
                let err = residual * inv_denom;
                old[fm.gi].1 += weight * err * err;
            }
            face_caches[fm.gi].push(super::FaceCache {
                unmoved_edge: fm.unmoved_edge,
                unmoved_residual,
            });
        }
    }
    // Batch the same full-cost probes as the scalar quality-constrained path.
    let mut differences = Vec::new();
    if g.minimum_quality() > 0. {
        let mut probes = Vec::new();
        let mut slots = Vec::new();
        for (i, group) in groups.iter().enumerate() {
            differences.push([old[i].1; 6]);
            if group.2.is_empty() {
                continue;
            }
            for (a, locked) in g.locked(origins[i]).into_iter().enumerate() {
                if locked {
                    continue;
                }
                for (side, sign) in [-1., 1.].into_iter().enumerate() {
                    let mut p = origins[i];
                    p[a] += sign * (h * 0.002);
                    probes.push(p);
                    slots.push((i, 2 * a + side));
                }
            }
        }
        let projected = project(
            &probes,
            &slots.iter().map(|&(i, _)| origins[i]).collect::<Vec<_>>(),
            &slots.iter().map(|&(i, _)| levels[i]).collect::<Vec<_>>(),
            g,
        )?;
        let valid: Vec<_> = slots
            .into_iter()
            .zip(projected)
            .filter_map(|((i, slot), p)| Some((i, slot, p?)))
            .collect();
        let queries: Vec<_> = valid
            .iter()
            .map(|&(i, _, candidate)| EvalQuery {
                group: groups[i],
                candidate,
                cavity: &cavities[i],
                cache: &face_caches[i],
                floor: 0.,
            })
            .collect();
        let scores = evaluate_cached(mesh, &queries, threshold, h, weight, g)?;
        for ((i, slot, _), (_, cost)) in valid.into_iter().zip(scores) {
            differences[i][slot] = cost;
        }
    }
    let mut best = origins.clone();
    let mut best_cost: Vec<_> = old.iter().map(|v| v.1).collect();
    let mut candidates = Vec::new();
    let mut owners = Vec::new();
    for (i, group) in groups.iter().enumerate() {
        if group.2.is_empty() && old[i].0 > 0.8_f64.powi(3) {
            continue;
        }
        let original = origins[i];
        let mut avg = [0.; 3];
        let mut count = 0;
        for &member in &group.0 {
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
            for w in [0.5, 0.25] {
                candidates.push(std::array::from_fn(|a| {
                    original[a] + w * (avg[a] - original[a])
                }));
                owners.push(i);
            }
        }
        let wall_normal = levels[i].map(|_| origin_grads[i]);
        let projected_grad = super::project_direction(grads[i], g.locked(original), wall_normal);
        let d = if !group.2.is_empty() && !differences.is_empty() {
            std::array::from_fn(|a| {
                super::finite_difference(differences[i][2 * a], differences[i][2 * a + 1])
            })
        } else if projected_grad.iter().all(|v| v.is_finite()) {
            [-projected_grad[0], -projected_grad[1], -projected_grad[2]]
        } else {
            [0.; 3]
        };
        let length = norm(d);
        if length > 1e-15 {
            let scale = if pass < 3 { 0.2 } else { 0.1 };
            let inv_len = 1. / length;
            for step in [scale, scale / 2., scale / 4., scale / 8.] {
                let factor = h * step * inv_len;
                candidates.push(std::array::from_fn(|a| original[a] + factor * d[a]));
                owners.push(i);
            }
        }
    }
    if !candidates.is_empty() {
        let projected = project(
            &candidates,
            &owners.iter().map(|&i| origins[i]).collect::<Vec<_>>(),
            &owners.iter().map(|&i| levels[i]).collect::<Vec<_>>(),
            g,
        )?;
        let valid: Vec<_> = projected
            .iter()
            .enumerate()
            .filter_map(|(j, p)| p.map(|p| (j, p)))
            .collect();
        let scores = evaluate_cached(
            mesh,
            &valid
                .iter()
                .map(|&(j, p)| {
                    let owner = owners[j];
                    EvalQuery {
                        group: groups[owner],
                        candidate: p,
                        cavity: cavities[owner].as_slice(),
                        cache: face_caches[owner].as_slice(),
                        floor: old[owner].0.min(0.65_f64.powi(3)) - 1e-12,
                    }
                })
                .collect::<Vec<_>>(),
            threshold,
            h,
            weight,
            g,
        )?;
        for ((j, p), (worst, cost)) in valid.into_iter().zip(scores) {
            let i = owners[j];
            if worst >= old[i].0.min(0.65_f64.powi(3)) - 1e-12 && cost < best_cost[i] {
                best[i] = p;
                best_cost[i] = cost;
            }
        }
    }
    for (i, point) in best.iter_mut().enumerate() {
        if *point == origins[i] && groups[i].2.is_empty() && old[i].0 < 0.65_f64.powi(3) {
            *point = super::improve_worst(mesh, groups[i], threshold, h, g);
        }
    }
    let accepted = surface_moves(
        mesh,
        &groups
            .iter()
            .zip(&best)
            .map(|(&group, &point)| (group, point))
            .collect::<Vec<_>>(),
        threshold,
        g,
    )?;
    Ok(best
        .into_iter()
        .zip(origins)
        .zip(accepted)
        .map(|((p, o), accepted)| if accepted { sub(p, o) } else { [0.; 3] })
        .collect())
}

/// Check only selected proposals, keeping callback work bounded and batched.
/// Projection already constrains vertices; these probes constrain face interiors.
/// A face already outside the tolerance may improve, but cannot become worse.
pub(super) fn surface_moves(
    mesh: &Mesh,
    queries: &[(&Group, Point)],
    threshold: f64,
    g: &impl Geometry,
) -> Result<Vec<bool>, String> {
    let mut accepted = vec![true; queries.len()];
    let Some(tolerance) = g.geometry_tolerance() else {
        return Ok(accepted);
    };
    let guard_orientation =
        g.minimum_quality() > 0. && g.constraints().is_none() && g.halfspaces().is_none();
    let band = g.band();
    for (chunk_index, chunk) in queries.chunks(128).enumerate() {
        g.check()?;
        let mut new_samples = Vec::new();
        let mut face_records = Vec::new();
        for (qi, &(group, candidate)) in chunk.iter().enumerate() {
            let delta = sub(candidate, mesh.points[group.0[0]]);
            if delta == [0.; 3] {
                continue;
            }
            for f in &group.2 {
                let old = f.map(|i| mesh.points[i]);
                let new = f.map(|i| {
                    if super::group_contains(&group.0, i) {
                        std::array::from_fn(|a| mesh.points[i][a] + delta[a])
                    } else {
                        mesh.points[i]
                    }
                });
                let normals = guard_orientation
                    .then(|| [old, new].map(|[a, b, c]| crate::cross(sub(b, a), sub(c, a))));
                new_samples.extend([
                    std::array::from_fn(|a| (new[0][a] + new[1][a] + new[2][a]) / 3.),
                    std::array::from_fn(|a| (new[0][a] + new[1][a]) * 0.5),
                    std::array::from_fn(|a| (new[1][a] + new[2][a]) * 0.5),
                    std::array::from_fn(|a| (new[2][a] + new[0][a]) * 0.5),
                ]);
                face_records.push((chunk_index * 128 + qi, old, normals));
            }
        }
        if new_samples.is_empty() {
            continue;
        }
        let (new_vals, new_grads) = if g.batched() {
            g.values_and_gradients(&new_samples)
        } else {
            let mut vals = Vec::with_capacity(new_samples.len());
            let mut grads = Vec::with_capacity(new_samples.len());
            for &p in &new_samples {
                let (v, gr) = g.value_and_gradient(p);
                vals.push(v);
                grads.push(gr);
            }
            (vals, grads)
        };
        let mut need_old_error = Vec::new();
        let mut need_old_orient = Vec::new();
        for ((owner, old, normals), (vals, grads)) in face_records.into_iter().zip(
            new_vals
                .as_chunks::<4>()
                .0
                .iter()
                .zip(new_grads.as_chunks::<4>().0),
        ) {
            if !accepted[owner] {
                continue;
            }
            if let Some([old_n, new_n]) = normals {
                let new_outward =
                    crate::geometry::faces_outward(new_n, grads[0], band && vals[0] < 0.);
                if !new_outward {
                    need_old_orient.push((owner, old_n, old));
                }
            }
            let mut new_err = 0_f64;
            for i in 0..4 {
                let residual = if band {
                    vals[i].abs() - threshold
                } else {
                    vals[i]
                };
                let distance = if residual == 0. {
                    0.
                } else {
                    residual.abs() / norm(grads[i])
                };
                new_err = new_err.max(distance);
            }
            if !new_err.is_finite() {
                accepted[owner] = false;
            } else if new_err > tolerance {
                need_old_error.push((owner, new_err, old));
            }
        }
        if !need_old_orient.is_empty() {
            let ocenters: Vec<Point> = need_old_orient
                .iter()
                .map(|(_, _, old)| {
                    std::array::from_fn(|a| (old[0][a] + old[1][a] + old[2][a]) / 3.)
                })
                .collect();
            let (ovals, ograds) = if g.batched() {
                g.values_and_gradients(&ocenters)
            } else {
                let mut vals = Vec::with_capacity(ocenters.len());
                let mut grads = Vec::with_capacity(ocenters.len());
                for &p in &ocenters {
                    let (v, gr) = g.value_and_gradient(p);
                    vals.push(v);
                    grads.push(gr);
                }
                (vals, grads)
            };
            for ((owner, old_n, _), (v, gr)) in need_old_orient
                .into_iter()
                .zip(ovals.into_iter().zip(ograds))
            {
                if crate::geometry::faces_outward(old_n, gr, band && v < 0.) {
                    accepted[owner] = false;
                }
            }
        }
        if !need_old_error.is_empty() {
            let mut old_samples = Vec::with_capacity(need_old_error.len() * 4);
            for (_, _, old) in &need_old_error {
                old_samples.extend([
                    std::array::from_fn(|a| (old[0][a] + old[1][a] + old[2][a]) / 3.),
                    std::array::from_fn(|a| (old[0][a] + old[1][a]) * 0.5),
                    std::array::from_fn(|a| (old[1][a] + old[2][a]) * 0.5),
                    std::array::from_fn(|a| (old[2][a] + old[0][a]) * 0.5),
                ]);
            }
            let (ovals, ograds) = if g.batched() {
                g.values_and_gradients(&old_samples)
            } else {
                let mut vals = Vec::with_capacity(old_samples.len());
                let mut grads = Vec::with_capacity(old_samples.len());
                for &p in &old_samples {
                    let (v, gr) = g.value_and_gradient(p);
                    vals.push(v);
                    grads.push(gr);
                }
                (vals, grads)
            };
            for ((owner, new_err, _), (grads, vals)) in need_old_error.into_iter().zip(
                ograds
                    .as_chunks::<4>()
                    .0
                    .iter()
                    .zip(ovals.as_chunks::<4>().0),
            ) {
                let mut old_err = 0_f64;
                for i in 0..4 {
                    let residual = if band {
                        vals[i].abs() - threshold
                    } else {
                        vals[i]
                    };
                    let distance = if residual == 0. {
                        0.
                    } else {
                        residual.abs() / norm(grads[i])
                    };
                    old_err = old_err.max(distance);
                }
                accepted[owner] &= new_err <= tolerance.max(old_err);
            }
        }
    }
    g.check()?;
    Ok(accepted)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::Geometry;

    struct LocalizedGradientField;

    impl Geometry for LocalizedGradientField {
        fn value(&self, p: Point) -> f64 {
            // Smooth field: z * (10 - 9.9 * exp(-50 * ((x - 0.5)^2 + y^2))) + 0.0002 * exp(-50 * ((x - 0.5)^2 + y^2))
            // At midpoint (0.5, 0, 0): value = 0.0002, grad = (0, 0, 0.1) => |v| / |grad| = 0.002 > 0.001.
            // At centroid (1/3, 1/3, 0): grad_z ~ 10.0 => |v_mid| / |grad_c| ~ 0.00002 << 0.001.
            let r2 = (p[0] - 0.5).powi(2) + p[1].powi(2);
            let bump = (-50.0 * r2).exp();
            p[2] * (10.0 - 9.9 * bump) + 0.0002 * bump
        }
        fn gradient(&self, p: Point) -> Point {
            let r2 = (p[0] - 0.5).powi(2) + p[1].powi(2);
            let bump = (-50.0 * r2).exp();
            let db_dx = -100.0 * (p[0] - 0.5) * bump;
            let db_dy = -100.0 * p[1] * bump;
            let scale = -9.9 * p[2] + 0.0002;
            [scale * db_dx, scale * db_dy, 10.0 - 9.9 * bump]
        }
        fn bounds(&self) -> [Point; 2] {
            [[-1.0, -1.0, -1.0], [2.0, 2.0, 2.0]]
        }
        fn contains(&self, _p: Point) -> bool {
            true
        }
        fn locked(&self, _p: Point) -> [bool; 3] {
            [false; 3]
        }
        fn rank(&self, _p: Point) -> [i64; 3] {
            [0; 3]
        }
        fn geometry_tolerance(&self) -> Option<f64> {
            Some(0.001)
        }
        fn band(&self) -> bool {
            false
        }
    }

    #[test]
    fn surface_moves_rejects_midpoint_error_even_when_centroid_gradient_is_large() {
        let mesh = Mesh {
            points: vec![[-0.4, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
            tets: Vec::new(),
            surface: vec![[0, 1, 2]],
        };
        let group: super::super::Group = (vec![0], Vec::new(), vec![[0, 1, 2]]);
        let candidate = [0.0, 0.0, 0.0];
        let accepted =
            surface_moves(&mesh, &[(&group, candidate)], 0.0, &LocalizedGradientField).unwrap();
        assert!(
            !accepted[0],
            "surface_moves must reject midpoint error 0.002 at tolerance 0.001"
        );
    }
}
