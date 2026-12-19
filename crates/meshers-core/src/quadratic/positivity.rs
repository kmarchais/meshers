//! Bound the determinant on a reference tet using the affine variation of its Jacobian.
use super::{Local, jacobian_matrix};
use crate::{Point, cross, dot};

type Matrix = [Point; 3];

impl Local {
    pub(super) fn positive(&self) -> bool {
        let corners = std::array::from_fn(|i| {
            let mut l = [0.; 4];
            l[i] = 1.;
            jacobian_matrix(&self.nodes, l)
        });
        // Absolute mixed-product error for normalized rows through depth 20.
        // See the three Gappa certificates in the Tet10 verification suite.
        let guard = 2_f64.powi(-32);
        let mut budget = 4096;
        bound(&corners, guard, 0, &mut budget)
    }
}

fn bound(corners: &[Matrix; 4], guard: f64, depth: usize, budget: &mut usize) -> bool {
    if *budget == 0 {
        return false;
    }
    *budget -= 1;
    if corners.iter().any(|m| {
        let d = dot(m[0], cross(m[1], m[2]));
        !d.is_finite() || d <= guard
    }) {
        return false;
    }
    // Each row is a convex combination of its four corner rows. By
    // multilinearity the determinant is a convex combination of these 64
    // triple products (even when the barycentric weights are shared).
    let mut mixed = [[[0.; 4]; 4]; 4];
    for (b, jb) in corners.iter().enumerate() {
        for (c, jc) in corners.iter().enumerate() {
            let normal = cross(jb[1], jc[2]);
            for (a, ja) in corners.iter().enumerate() {
                mixed[a][b][c] = dot(ja[0], normal);
            }
        }
    }
    if mixed.iter().flatten().flatten().all(|&d| d > guard) {
        return true;
    }
    if depth >= 20 {
        return false;
    }
    // Split where the determinant bound varies. Shear can change the matrix
    // substantially along an edge while leaving every triple product unchanged.
    let mut edge = (0, 1);
    let mut largest = 0.;
    for i in 0..4 {
        for j in 0..i {
            let mut difference: f64 = 0.;
            #[allow(clippy::needless_range_loop)]
            for a in 0..4 {
                for b in 0..4 {
                    difference = difference
                        .max((mixed[i][a][b] - mixed[j][a][b]).abs())
                        .max((mixed[a][i][b] - mixed[a][j][b]).abs())
                        .max((mixed[a][b][i] - mixed[a][b][j]).abs());
                }
            }
            if difference > largest {
                largest = difference;
                edge = (i, j);
            }
        }
    }
    let (i, j) = edge;
    let midpoint = std::array::from_fn(|r| {
        std::array::from_fn(|c| 0.5 * corners[i][r][c] + 0.5 * corners[j][r][c])
    });
    [i, j].into_iter().all(|k| {
        let mut child = *corners;
        child[k] = midpoint;
        bound(&child, guard, depth + 1, budget)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quadratic::{EDGES, jacobian, samples};

    fn map_nodes(map: impl Fn([f64; 3]) -> Point) -> [Point; 10] {
        let vertices = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        std::array::from_fn(|i| {
            if i < 4 {
                return map(vertices[i]);
            }
            let [a, b] = EDGES[i - 4];
            map(std::array::from_fn(|k| {
                (vertices[a][k] + vertices[b][k]) / 2.
            }))
        })
    }

    #[test]
    fn small_cross_product_must_not_hide_a_fold() {
        // Before normalization, two terms of the cross product rounded to
        // zero. The first map is inverted. The second has a positive linear
        // parent but determinant (16r - 4) * 2^-476, negative on r < 1/4.
        for curved in [false, true] {
            let nodes = map_nodes(|[r, s, t]| {
                let z = if curved { r * (1. - r) } else { r };
                [
                    (r - 8. * s) * 2_f64.powi(600),
                    (2. * s + t) * 2_f64.powi(-538),
                    (2. * t + z) * 2_f64.powi(-538),
                ]
            });
            let local = Local::new(&nodes).unwrap();
            assert!(!local.positive());
            assert!(local.sampled_ratio(&samples()) <= 0.);
            if !curved {
                let expected = -4. * 2_f64.powi(-476) / 6.;
                assert!((crate::quadratic::signed_volume(&nodes) / expected - 1.).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn positive_with_extreme_scales_and_offsets() {
        let tiny = f64::from_bits(2);
        for nodes in [
            map_nodes(|p| p.map(|x| tiny * x)),
            map_nodes(|[r, s, t]| [(2. * r - 1.) * f64::MAX, s, t]),
            map_nodes(|[r, s, t]| {
                [
                    r * 2_f64.powi(900),
                    s * 2_f64.powi(-600),
                    t * 2_f64.powi(-600),
                ]
            }),
        ] {
            let local = Local::new(&nodes).unwrap();
            assert!(local.positive());
            assert!((local.sampled_ratio(&samples()) - 1.).abs() < 1e-14);
        }
        let invalid = map_nodes(|[r, s, _]| [r, s, f64::INFINITY]);
        assert!(Local::new(&invalid).is_none());
    }

    #[test]
    fn fold_between_positive_samples_and_valid_twist() {
        let nodes = map_nodes(|p| p);
        let folded = nodes.map(|[r, s, t]| [r, (r - 0.38) * s, (r - 0.42) * t]);
        assert!(samples().iter().all(|&l| jacobian(&folded, l) > 0.));
        assert!(!Local::new(&folded).unwrap().positive());
        let twist =
            nodes.map(|[r, s, t]| [r, (r - 0.4) * s - 0.025 * t, (r - 0.4) * t + 0.025 * s]);
        assert!(Local::new(&twist).unwrap().positive());
        assert!(Local::new(&nodes).unwrap().positive());
    }
}
