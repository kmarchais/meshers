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

fn evaluate_cached(
    mesh: &Mesh,
    queries: &[(&Group, Point, &[super::FaceCache])],
    threshold: f64,
    h: f64,
    weight: f64,
    g: &impl Geometry,
) -> Result<Vec<(f64, f64)>, String> {
    let mut results = Vec::with_capacity(queries.len());
    let band = g.band();
    for chunk in queries.chunks(128) {
        g.check()?;
        let mut current = Vec::with_capacity(chunk.len());
        let mut samples = Vec::new();
        let mut meta: Vec<(usize, super::FaceCache, usize)> = Vec::new();
        for (qi, &(group, candidate, cache)) in chunk.iter().enumerate() {
            let (members, cells, faces) = group;
            let delta = sub(candidate, mesh.points[members[0]]);
            let move_point = |i| {
                if super::group_contains(members, i) {
                    std::array::from_fn(|a| mesh.points[i][a] + delta[a])
                } else {
                    mesh.points[i]
                }
            };
            let mut worst = 1_f64;
            let mut cost = 0.;
            for &ci in cells {
                let p = mesh.tets[ci].map(move_point);
                let det = determinant(p);
                if det <= h * h * h * 1e-8 {
                    worst = 0.;
                    cost = f64::INFINITY;
                    break;
                }
                let l2 = super::tet_edge_l2(p);
                let q = 432. * det * det / (l2 * l2 * l2);
                worst = worst.min(q);
                cost += 1. / (q * q);
            }
            current.push((worst, cost));
            if !cost.is_finite() || weight == 0. {
                continue;
            }
            for (fi, f) in faces.iter().enumerate() {
                let fc = cache[fi];
                let p = f.map(move_point);
                let c: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
                let start = samples.len();
                samples.push(c);
                let edges = [
                    (0usize, 1usize, 2u8),
                    (1usize, 2usize, 0u8),
                    (2usize, 0usize, 1u8),
                ];
                let mut count = 1usize;
                for (a, b, tag) in edges {
                    if fc.unmoved_edge != tag {
                        samples.push(std::array::from_fn(|k| (p[a][k] + p[b][k]) * 0.5));
                        count += 1;
                    }
                }
                meta.push((qi, fc, count));
                let _ = start;
            }
        }
        if !samples.is_empty() {
            let values = g.values(&samples);
            let mut cursor = 0usize;
            for (owner, fc, count) in meta {
                let slice = &values[cursor..cursor + count];
                let inv_denom = fc.inv_denom;
                let vc = slice[0];
                let rc = if band { vc.abs() - threshold } else { vc };
                let ec = rc * inv_denom;
                current[owner].1 += weight * ec * ec;
                let mut idx = 1usize;
                for tag in [2u8, 0u8, 1u8] {
                    let residual = if fc.unmoved_edge == tag {
                        fc.unmoved_residual
                    } else {
                        let v = slice[idx];
                        idx += 1;
                        if band { v.abs() - threshold } else { v }
                    };
                    let err = residual * inv_denom;
                    current[owner].1 += weight * err * err;
                }
                cursor += count;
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
    let mut face_caches: Vec<Vec<super::FaceCache>> = groups
        .iter()
        .map(|grp| Vec::with_capacity(grp.2.len()))
        .collect();
    let mut centers = Vec::new();
    let mut mid_samples = Vec::new();
    let mut face_meta = Vec::new();
    for (gi, &group) in groups.iter().enumerate() {
        let (members, cells, faces) = group;
        let mut worst = 1_f64;
        let mut cost = 0.;
        let mut grad = [0.; 3];
        for &ci in cells {
            let tet = mesh.tets[ci];
            let p = tet.map(|i| mesh.points[i]);
            let det = determinant(p);
            if det <= det_min {
                worst = 0.;
                cost = f64::INFINITY;
                grad = [0.; 3];
                break;
            }
            let l2 = super::tet_edge_l2(p);
            let q = 432. * det * det / (l2 * l2 * l2);
            worst = worst.min(q);
            let c = 1. / (q * q);
            cost += c;
            let coeff_l = 6. * c / l2;
            let coeff_d = 4. * c / det;
            for (k, &vi) in tet.iter().enumerate() {
                if super::group_contains(members, vi) {
                    let gd = super::tet_det_grad(p, k);
                    let gl = super::tet_l2_grad(p, k);
                    for a in 0..3 {
                        grad[a] += coeff_l * gl[a] - coeff_d * gd[a];
                    }
                }
            }
        }
        old.push((worst, cost));
        grads[gi] = grad;
        if cost.is_finite() && weight > 0. && !faces.is_empty() {
            for f in faces {
                let p = f.map(|i| mesh.points[i]);
                let c: Point = std::array::from_fn(|a| (p[0][a] + p[1][a] + p[2][a]) / 3.);
                let m0 = super::group_contains(members, f[0]);
                let m1 = super::group_contains(members, f[1]);
                let m2 = super::group_contains(members, f[2]);
                let unmoved_edge = if m0 && !m1 && !m2 {
                    0u8
                } else if m1 && !m0 && !m2 {
                    1u8
                } else if m2 && !m0 && !m1 {
                    2u8
                } else {
                    3u8
                };
                let alphas = [
                    (usize::from(m0) + usize::from(m1) + usize::from(m2)) as f64 / 3.,
                    (usize::from(m0) + usize::from(m1)) as f64 * 0.5,
                    (usize::from(m1) + usize::from(m2)) as f64 * 0.5,
                    (usize::from(m2) + usize::from(m0)) as f64 * 0.5,
                ];
                centers.push(c);
                mid_samples.extend([
                    std::array::from_fn(|a| (p[0][a] + p[1][a]) * 0.5),
                    std::array::from_fn(|a| (p[1][a] + p[2][a]) * 0.5),
                    std::array::from_fn(|a| (p[2][a] + p[0][a]) * 0.5),
                ]);
                face_meta.push((gi, alphas, unmoved_edge));
            }
        }
    }
    if !centers.is_empty() {
        let (center_vals, center_grads) = g.values_and_gradients(&centers);
        let mid_vals = g.values(&mid_samples);
        for (((gi, alphas, unmoved_edge), (vc, gc)), mids) in face_meta
            .into_iter()
            .zip(center_vals.into_iter().zip(center_grads))
            .zip(mid_vals.as_chunks::<3>().0)
        {
            let inv_denom = 1. / (norm(gc) * denom_scale);
            let inv_denom2 = inv_denom * inv_denom;
            let vals = [vc, mids[0], mids[1], mids[2]];
            let slot_tags = [3u8, 2u8, 0u8, 1u8];
            let mut unmoved_residual = 0.;
            for (slot, (v, alpha)) in vals.into_iter().zip(alphas).enumerate() {
                let (residual, sgn) = if band {
                    (v.abs() - threshold, if v < 0. { -1. } else { 1. })
                } else {
                    (v, 1.)
                };
                if slot > 0 && slot_tags[slot] == unmoved_edge {
                    unmoved_residual = residual;
                }
                let error = residual * inv_denom;
                old[gi].1 += weight * error * error;
                if alpha > 0. {
                    let factor = 2. * weight * residual * inv_denom2 * alpha * sgn;
                    for a in 0..3 {
                        grads[gi][a] += factor * gc[a];
                    }
                }
            }
            face_caches[gi].push(super::FaceCache {
                inv_denom,
                unmoved_edge,
                unmoved_residual,
            });
        }
    }
    let mut best = origins.clone();
    let mut best_cost: Vec<_> = old.iter().map(|v| v.1).collect();
    let mut best_worst: Vec<_> = old.iter().map(|v| v.0).collect();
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
        let projected_grad = super::project_direction(
            grads[i],
            g.locked(original),
            levels[i].map(|_| origin_grads[i]),
        );
        let d = [-projected_grad[0], -projected_grad[1], -projected_grad[2]];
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
                .map(|&(j, p)| (groups[owners[j]], p, face_caches[owners[j]].as_slice()))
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
                best_worst[i] = worst;
            }
        }
    }
    for (i, point) in best.iter_mut().enumerate() {
        if groups[i].2.is_empty()
            && old[i].0 < 0.65_f64.powi(3)
            && (*point == origins[i] || best_worst[i] <= old[i].0 + 1e-12)
        {
            let candidate = super::improve_worst(mesh, groups[i], threshold, h, g);
            if candidate != origins[i] {
                *point = candidate;
            }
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
        let mut centers = Vec::new();
        let mut mids = Vec::new();
        let mut face_records = Vec::new();
        for (qi, &(group, candidate)) in chunk.iter().enumerate() {
            let delta = sub(candidate, mesh.points[group.0[0]]);
            if delta == [0.; 3] {
                continue;
            }
            for f in &group.2 {
                let old = f.map(|i| mesh.points[i]);
                let m0 = super::group_contains(&group.0, f[0]);
                let m1 = super::group_contains(&group.0, f[1]);
                let m2 = super::group_contains(&group.0, f[2]);
                let new = [
                    if m0 {
                        std::array::from_fn(|a| old[0][a] + delta[a])
                    } else {
                        old[0]
                    },
                    if m1 {
                        std::array::from_fn(|a| old[1][a] + delta[a])
                    } else {
                        old[1]
                    },
                    if m2 {
                        std::array::from_fn(|a| old[2][a] + delta[a])
                    } else {
                        old[2]
                    },
                ];
                let normals = guard_orientation
                    .then(|| [old, new].map(|[a, b, c]| crate::cross(sub(b, a), sub(c, a))));
                let center = std::array::from_fn(|a| (new[0][a] + new[1][a] + new[2][a]) / 3.);
                let mid_start = mids.len();
                if m0 || m1 {
                    mids.push(std::array::from_fn(|a| (new[0][a] + new[1][a]) * 0.5));
                }
                if m1 || m2 {
                    mids.push(std::array::from_fn(|a| (new[1][a] + new[2][a]) * 0.5));
                }
                if m2 || m0 {
                    mids.push(std::array::from_fn(|a| (new[2][a] + new[0][a]) * 0.5));
                }
                let mid_count = mids.len() - mid_start;
                centers.push(center);
                face_records.push((
                    chunk_index * 128 + qi,
                    old,
                    new,
                    normals,
                    mid_start,
                    mid_count,
                ));
            }
        }
        if centers.is_empty() {
            continue;
        }
        let (center_vals, center_grads) = if g.batched() {
            g.values_and_gradients(&centers)
        } else {
            let mut vals = Vec::with_capacity(centers.len());
            let mut grads = Vec::with_capacity(centers.len());
            for &p in &centers {
                let (v, gr) = g.value_and_gradient(p);
                vals.push(v);
                grads.push(gr);
            }
            (vals, grads)
        };
        let mid_vals = if mids.is_empty() {
            Vec::new()
        } else if g.batched() {
            g.values(&mids)
        } else {
            mids.iter().map(|&p| g.value(p)).collect()
        };
        let mut need_exact_mids = Vec::new();
        let mut need_old_error = Vec::new();
        let mut need_old_orient = Vec::new();
        for (idx, ((owner, old, new, normals, mid_start, mid_count), (vc, gc))) in face_records
            .iter()
            .zip(
                center_vals
                    .iter()
                    .copied()
                    .zip(center_grads.iter().copied()),
            )
            .enumerate()
        {
            if !accepted[*owner] {
                continue;
            }
            let gc_norm = norm(gc);
            let res_c = if band { vc.abs() - threshold } else { vc };
            let dist_c = if res_c == 0. {
                0.
            } else {
                res_c.abs() / gc_norm
            };
            if !dist_c.is_finite() {
                accepted[*owner] = false;
                continue;
            }
            if let Some([old_n, new_n]) = *normals {
                let new_outward = crate::geometry::faces_outward(new_n, gc, band && vc < 0.);
                if !new_outward {
                    need_old_orient.push((*owner, old_n, *old));
                }
            }
            // Fast conservative bound using centroid gradient norm: only compute
            // exact midpoint gradients when a midpoint's estimate is within 2x of tolerance.
            let mut mid_suspect = false;
            for &mv in &mid_vals[*mid_start..*mid_start + *mid_count] {
                let res_m = if band { mv.abs() - threshold } else { mv };
                let est = if res_m == 0. {
                    0.
                } else {
                    res_m.abs() / gc_norm
                };
                if !est.is_finite() || est > 0.5 * tolerance {
                    mid_suspect = true;
                    break;
                }
            }
            if mid_suspect {
                need_exact_mids.push((*owner, dist_c, *old, *new, *mid_start, *mid_count, idx));
            } else if dist_c > tolerance {
                need_old_error.push((*owner, dist_c, *old));
            }
        }
        if !need_exact_mids.is_empty() {
            let mut exact_pts = Vec::new();
            for &(_, _, _, _, mid_start, mid_count, _) in &need_exact_mids {
                exact_pts.extend_from_slice(&mids[mid_start..mid_start + mid_count]);
            }
            let exact_grads = if g.batched() {
                g.gradients(&exact_pts)
            } else {
                exact_pts.iter().map(|&p| g.gradient(p)).collect()
            };
            let mut cursor = 0usize;
            for (owner, dist_c, old, _, mid_start, mid_count, _) in need_exact_mids {
                let mut new_err = dist_c;
                for k in 0..mid_count {
                    let mv = mid_vals[mid_start + k];
                    let res_m = if band { mv.abs() - threshold } else { mv };
                    let d = if res_m == 0. {
                        0.
                    } else {
                        res_m.abs() / norm(exact_grads[cursor + k])
                    };
                    new_err = new_err.max(d);
                }
                cursor += mid_count;
                if !new_err.is_finite() {
                    accepted[owner] = false;
                } else if new_err > tolerance {
                    need_old_error.push((owner, new_err, old));
                }
            }
        }
        if !need_old_orient.is_empty() {
            let ocenters: Vec<Point> = need_old_orient
                .iter()
                .map(|(_, _, old)| {
                    std::array::from_fn(|a| (old[0][a] + old[1][a] + old[2][a]) / 3.)
                })
                .collect();
            let (ovals, ograds) = g.values_and_gradients(&ocenters);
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
            let (ovals, ograds) = g.values_and_gradients(&old_samples);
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
