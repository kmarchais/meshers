use super::*;
use std::f64::consts::TAU;

fn jacobian(points: &[Point; 8], t: Point) -> f64 {
    let mut deriv = [[0.; 3]; 3];
    for (&corner, &p) in CORNERS.iter().zip(points) {
        let weight: Point = std::array::from_fn(|a| if corner[a] == 1 { t[a] } else { 1. - t[a] });
        for a in 0..3 {
            let sign = if corner[a] == 1 { 1. } else { -1. };
            let w = sign * weight[(a + 1) % 3] * weight[(a + 2) % 3];
            for (x, y) in deriv[a].iter_mut().zip(p) {
                *x += w * y;
            }
        }
    }
    dot(deriv[0], cross(deriv[1], deriv[2]))
}

// The trilinear map's determinant has degree two per axis. The sum of
// the Bernstein coefficients integrates it, and their minimum bounds it.
fn metrics(points: &[Point], cells: &[[usize; 8]]) -> Result<(f64, f64), String> {
    let mut volume = 0.;
    let mut minimum = f64::INFINITY;
    for c in cells {
        let local = c.map(|i| sub(points[i], points[c[0]]));
        let mut coefficients = [0.; 27];
        for i in indices([3; 3]) {
            coefficients[linear(i, [3; 3])] = jacobian(&local, i.map(|x| x as f64 / 2.));
        }
        for axis in 0..3 {
            let stride = [9, 3, 1][axis];
            for i in indices([3; 3]).filter(|i| i[axis] == 1) {
                let j = linear(i, [3; 3]);
                coefficients[j] = 2. * coefficients[j]
                    - 0.5 * (coefficients[j - stride] + coefficients[j + stride]);
            }
        }
        for coeff in coefficients {
            if !coeff.is_finite() || coeff <= 0. {
                return Err("Could not certify a positive Hex8 Jacobian".into());
            }
            minimum = minimum.min(coeff);
        }
        volume += coefficients.iter().sum::<f64>() / 27.;
    }
    Ok((volume, minimum))
}

pub(super) fn mesh(
    points: Vec<Point>,
    cells: Vec<[usize; 8]>,
    boundary: Boundary,
    nfaces: usize,
) -> Result<Mesh, String> {
    let (volume, minimum) = metrics(&points, &cells).map_err(meshing_failed)?;
    let masks = boundary.masks(points.len());
    Ok(Mesh {
        points,
        cells: Cells::Hex8(cells),
        surface: Surface::Quad4(boundary.quads),
        boundary_tags: boundary.tags,
        constraint_masks: Some(masks),
        constraint_names: face_names(nfaces),
        diagnostics: json!({"minimum_jacobian_bound":minimum,"volume":volume})
            .as_object()
            .unwrap()
            .clone(),
    })
}

#[derive(Deserialize)]
struct Section {
    center: Point,
    u: Point,
    v: Point,
    sweep: Point,
    radii: [f64; 2],
    seam_angles: [f64; 2],
    minimum_sectors: usize,
    wall_tags: [u32; 2],
    cap_tags: [u32; 2],
    rails: [[Point; 2]; 2],
}

pub(super) fn annular(data: &Value, options: &Options) -> Result<Mesh, String> {
    let s = Section::deserialize(data).map_err(|e| e.to_string())?;
    let [inner, outer] = s.radii;
    let budget = options.max_tetrahedra;
    let message = "Annular grid exceeds the cell budget";
    let radial = count((outer - inner) / options.size, budget, message)?;
    let angular = count(TAU * outer / options.size, budget, message)?
        .max(s.minimum_sectors)
        .max(3);
    let axial = count(straight_ratio(norm(s.sweep), options.size), budget, message)?;
    let shape = [radial, angular, axial];
    checked_cells(shape, budget, message)?;
    let nodes = [radial + 1, angular, axial + 1];
    let step = TAU / angular as f64;
    let [bore, exterior] = s.seam_angles;
    let column = ((exterior - bore) / step).round_ties_even();
    let shift = (exterior - bore) - column * step;
    let outer_column = (column as i64).rem_euclid(angular as i64) as usize;
    let id = |[r, a, z]: Index| linear([r, a % angular, z], nodes);
    let points = indices(nodes)
        .map(|[r, a, z]| {
            let t = z as f64 / axial as f64;
            let rail = if r == 0 && a == 0 {
                Some(&s.rails[0])
            } else if r == radial && a == outer_column {
                Some(&s.rails[1])
            } else {
                None
            };
            if let Some(&[start, end]) = rail {
                if z == axial {
                    return end;
                }
                return std::array::from_fn(|d| start[d] + t * (end[d] - start[d]));
            }
            let fraction = r as f64 / radial as f64;
            let radius = inner + fraction * (outer - inner);
            let (sin, cos) = (bore + a as f64 * step + fraction * shift).sin_cos();
            std::array::from_fn(|d| {
                s.center[d] + radius * cos * s.u[d] + radius * sin * s.v[d] + t * s.sweep[d]
            })
        })
        .collect();
    let cells = indices(shape).map(|i| corners_at(i, id)).collect();
    let mut boundary = Boundary::default();
    for (side, tag) in [
        (0, s.wall_tags[0]),
        (1, s.wall_tags[1]),
        (4, s.cap_tags[0]),
        (5, s.cap_tags[1]),
    ] {
        if !(1..=4).contains(&tag) {
            return Err("Invalid annular CAD face tag".into());
        }
        boundary.append_side(shape, side, tag, false, id);
    }
    let mut mesh = mesh(points, cells, boundary, 4)?;
    mesh.diagnostics.insert("grid_cells".into(), json!(shape));
    Ok(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interior_fold_fails_despite_positive_corner_determinants() {
        let points = [
            [1., 0., 1.],
            [0., -1., 2.],
            [1., 3., 2.],
            [2., -1., 1.],
            [1., -2., 3.],
            [2., 2., -1.],
            [2., 2., 0.],
            [0., 3., -1.],
        ];
        for corner in CORNERS {
            assert!(jacobian(&points, corner.map(|x| x as f64)) > 0.);
        }
        assert!(metrics(&points, &[[0, 1, 2, 3, 4, 5, 6, 7]]).is_err());
    }
}
