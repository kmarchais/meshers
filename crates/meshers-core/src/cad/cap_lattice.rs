//! Seed a triangular lattice in the interior of a sampled prism cap.
use spade::Point2;

pub(super) fn seeds(
    xy: &[[f64; 2]],
    segments: &[[usize; 2]],
    size: f64,
    max_triangles: usize,
) -> Result<Vec<Point2<f64>>, String> {
    // Use a sampled boundary edge as the lattice axis. Work relative to an
    // input vertex so translations do not affect the lattice phase.
    let length = |[a, b]: [usize; 2]| (xy[b][0] - xy[a][0]).hypot(xy[b][1] - xy[a][1]);
    let &[a, b] = segments
        .iter()
        .max_by(|&&i, &&j| length(i).total_cmp(&length(j)))
        .unwrap();
    let len = length([a, b]);
    if !len.is_finite() || len <= 0. {
        return Err("invalid CAD boundary edge length".into());
    }
    let u = [(xy[b][0] - xy[a][0]) / len, (xy[b][1] - xy[a][1]) / len];
    let origin = xy[a];
    let local: Vec<_> = xy
        .iter()
        .map(|p| {
            let x = p[0] - origin[0];
            let y = p[1] - origin[1];
            [x * u[0] + y * u[1], y * u[0] - x * u[1]]
        })
        .collect();
    let bottom = local.iter().map(|p| p[1]).fold(f64::INFINITY, f64::min);
    let top = local.iter().map(|p| p[1]).fold(f64::NEG_INFINITY, f64::max);
    let left = local.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
    // Keep an equilateral interior triangle inside Spade's cap area limit.
    let pitch = len.max(0.94 * size).min(size * (1. - 1e-8));
    let ideal_dy = pitch * (3_f64.sqrt() / 2.);
    let rows = ((top - bottom) / ideal_dy).ceil() as usize;
    if rows == 0 || rows > max_triangles.saturating_add(xy.len()) || !(pitch > 0. && top > bottom) {
        return Err("CAD cap lattice exceeds max_tetrahedra".into());
    }
    let dy = (top - bottom) / rows as f64;
    let clearance = pitch * 0.79;
    let mut scans = vec![(Vec::new(), Vec::new()); rows];
    // Clip each segment to the rows it meets. Sorting the crossings in pairs
    // excludes holes. Keep sites clear of each segment, including long trims.
    for &[i, j] in segments {
        let [ax, ay] = local[i];
        let [bx, by] = local[j];
        let first = (((ay.min(by) - clearance - bottom) / dy).ceil() as usize).max(1);
        let last = (((ay.max(by) + clearance - bottom) / dy).floor() as usize).min(rows - 1);
        for (row, (crossings, blocked)) in scans.iter_mut().enumerate().take(last + 1).skip(first) {
            let y = bottom + row as f64 * dy;
            if (ay > y) != (by > y) {
                crossings.push(ax + (y - ay) / (by - ay) * (bx - ax));
            }
            // Bound the piece within a clearance-wide horizontal strip.
            let (x1, x2) = if ay == by {
                (ax, bx)
            } else {
                let x_at = |h: f64| ax + ((h - ay) / (by - ay)).clamp(0., 1.) * (bx - ax);
                (x_at(y - clearance), x_at(y + clearance))
            };
            blocked.push((x1.min(x2) - clearance, x1.max(x2) + clearance));
        }
    }
    let mut seeds = Vec::new();
    for (row, (mut crossings, mut blocked)) in scans.into_iter().enumerate().skip(1) {
        let y = bottom + row as f64 * dy;
        let x0 = left + if row % 2 == 0 { 0. } else { pitch / 2. };
        crossings.sort_unstable_by(f64::total_cmp);
        blocked.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let mut next = 0;
        let mut until = f64::NEG_INFINITY;
        let (spans, remainder) = crossings.as_chunks::<2>();
        if !remainder.is_empty() {
            return Err("unpaired crossings in CAD boundary loops".into());
        }
        for span in spans {
            let first = ((span[0] - x0) / pitch).ceil() as i64;
            let last = ((span[1] - x0) / pitch).floor() as i64;
            let mut k = first;
            while k <= last {
                let x = x0 + k as f64 * pitch;
                while next < blocked.len() && blocked[next].0 <= x {
                    until = until.max(blocked[next].1);
                    next += 1;
                }
                if x <= until {
                    // A long thin cap can exclude an entire row. Skip that strip.
                    let end = ((until - x0) / pitch).floor() as i64;
                    k = k.max(end);
                } else if x > span[0] && x < span[1] {
                    if xy.len().saturating_sub(2) + 2 * seeds.len() + 2 > max_triangles {
                        return Err("CAD cap lattice exceeds max_tetrahedra".into());
                    }
                    seeds.push(Point2::new(
                        origin[0] + x * u[0] - y * u[1],
                        origin[1] + x * u[1] + y * u[0],
                    ));
                }
                if k >= last {
                    break;
                }
                k += 1;
            }
        }
    }
    Ok(seeds)
}

#[cfg(test)]
mod tests {
    #[test]
    fn long_trim_can_exclude_a_whole_row() {
        let xy = [[0., 0.], [1e12, 0.], [1e12, 1.], [0., 1.]];
        let segments = [[0, 1], [1, 2], [2, 3], [3, 0]];
        assert!(super::seeds(&xy, &segments, 1., 2).unwrap().is_empty());
    }
}
