use meshers_core::{
    Point, determinant,
    fields::interface_faces,
    laguerre::{Partition, partition},
};

const POINTS: [Point; 4] = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
const FACES: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];
const TET: [[usize; 4]; 1] = [[0, 1, 2, 3]];

fn volume6(mesh: &Partition, region: u32) -> f64 {
    mesh.tetrahedra
        .iter()
        .zip(&mesh.regions)
        .filter(|&(_, r)| *r == region)
        .map(|(t, _)| determinant(t.map(|j| mesh.points[j])))
        .sum()
}

#[test]
fn weighted_cut_has_analytic_volume_and_orientation() {
    let sites = [POINTS[0], POINTS[1]];
    let m = partition(&POINTS, &TET, &FACES, &sites, &[0., 0.5]).unwrap();
    // x = 1/4 leaves a similar tetrahedron of linear scale 3/4.
    assert!((volume6(&m, 1) - 0.75f64.powi(3)).abs() < 1e-14);
    assert!((volume6(&m, 0) + volume6(&m, 1) - 1.).abs() < 1e-14);
    let faces = interface_faces(&m.tetrahedra, &m.regions, &[]).unwrap();
    assert_eq!(faces.len(), 1);
    assert_eq!(faces[0].regions, [0, 1]);
    let [a, b, c] = faces[0].nodes.map(|i| m.points[i]);
    assert!(determinant([a, b, c, POINTS[1]]) > 0.);
    for p in [a, b, c] {
        assert!((p[0] - 0.25).abs() < 1e-14);
    }
}

#[test]
fn preserves_a_grain_without_a_winning_corner_and_empty_site_ids() {
    let sites = [POINTS[0], [5., 0., 0.], [0.5, 0., 0.], POINTS[1]];
    let m = partition(&POINTS, &TET, &FACES, &sites, &[0.; 4]).unwrap();
    assert_eq!(volume6(&m, 1), 0.);
    assert!((volume6(&m, 2) - (0.75f64.powi(3) - 0.25f64.powi(3))).abs() < 1e-14);
    assert_eq!(m.points.len(), 10);
}

#[test]
fn shared_face_cut_and_four_way_junction() {
    let points = [POINTS[0], POINTS[1], POINTS[2], POINTS[3], [0., 0., -1.]];
    let cells = [[0, 1, 2, 3], [0, 2, 1, 4]];
    let faces = [
        [1, 2, 3],
        [0, 3, 2],
        [0, 1, 3],
        [2, 1, 4],
        [0, 4, 1],
        [0, 2, 4],
    ];
    let sites = [[0., 0., 0.], [0.4, 0., 0.], [0., 0.4, 0.], [0., 0., 0.4]];
    let mut m = partition(&points, &cells, &faces, &sites, &[0.; 4]).unwrap();
    let at = |p: &Point| p.iter().all(|&x| (x - 0.2).abs() < 1e-12);
    assert_eq!(m.points.iter().filter(|p| at(p)).count(), 1);
    let sums: [f64; 4] = std::array::from_fn(|i| volume6(&m, i as u32));
    assert!((sums.iter().sum::<f64>() - 2.).abs() < 1e-13);
    m.improve(&[0; 6], 0.).unwrap();
    for (i, s) in sums.iter().enumerate() {
        assert!((volume6(&m, i as u32) - s).abs() < 1e-13);
    }
}

#[test]
fn rejects_invalid_inputs() {
    let sites = [POINTS[0], POINTS[1]];
    let run = |p: &[Point], w: &[f64]| partition(&POINTS, &TET, &FACES, p, w);
    assert!(run(&sites, &[0.]).is_err());
    assert!(run(&sites, &[0., f64::NAN]).is_err());
    assert!(run(&[sites[0]; 2], &[0.; 2]).is_err());
    assert!(partition(&POINTS, &TET, &FACES[..3], &sites, &[0.; 2]).is_err());
    assert!(partition(&POINTS, &[[0, 2, 1, 3]], &FACES, &sites, &[0.; 2]).is_err());
}

#[test]
fn distant_empty_site_does_not_remove_a_thin_grain() {
    // The bisector x = 0.01 cuts off a tetrahedron of linear scale 0.99.
    let sites = [POINTS[0], POINTS[1], [1e6, 0., 0.]];
    let m = partition(&POINTS, &TET, &FACES, &sites, &[0., 0.98, 0.]).unwrap();
    assert!((volume6(&m, 1) - 0.99_f64.powi(3)).abs() < 1e-14);
    assert_eq!(volume6(&m, 2), 0.);
}
