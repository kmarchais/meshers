use meshers_core::{
    GyroidOptions, Point, Tet, determinant, dot,
    fields::interface_faces,
    generate_gyroid,
    laguerre::{Partition, partition, partition_images},
    quality, sub,
};
use std::collections::{BTreeMap, HashMap};
use std::time::Instant;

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

// ---------------------------------------------------------------------------
// Test helpers & naive brute-force reference for differential verification
// ---------------------------------------------------------------------------

struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    fn point_unit(&mut self) -> Point {
        [self.f64(), self.f64(), self.f64()]
    }
}

fn ref_tet_faces(t: &Tet) -> [[usize; 3]; 4] {
    [
        [t[1], t[2], t[3]],
        [t[0], t[3], t[2]],
        [t[0], t[1], t[3]],
        [t[0], t[2], t[1]],
    ]
}

fn ref_face_key(mut f: [usize; 3]) -> [usize; 3] {
    f.sort_unstable();
    f
}

fn ref_lerp(a: Point, b: Point, t: f64) -> Point {
    std::array::from_fn(|i| a[i] + t * (b[i] - a[i]))
}

fn periodic_cube_mesh(n: usize) -> (Vec<Point>, Vec<Tet>, Vec<[usize; 3]>, Vec<u32>) {
    let m = n + 1;
    let h = 1.0 / n as f64;
    let mut points = Vec::with_capacity(m * m * m);
    for z in 0..=n {
        for y in 0..=n {
            for x in 0..=n {
                points.push([x as f64 * h, y as f64 * h, z as f64 * h]);
            }
        }
    }
    let id = |x: usize, y: usize, z: usize| x + m * (y + m * z);
    let dx = 1;
    let dy = m;
    let dz = m * m;
    let perms = [
        [dx, dy, dz],
        [dx, dz, dy],
        [dy, dx, dz],
        [dy, dz, dx],
        [dz, dx, dy],
        [dz, dy, dx],
    ];
    let mut tets = Vec::with_capacity(6 * n * n * n);
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let c0 = id(x, y, z);
                for [a, b, c] in perms {
                    let mut t = [c0, c0 + a, c0 + a + b, c0 + a + b + c];
                    if determinant(t.map(|i| points[i])) < 0. {
                        t.swap(1, 2);
                    }
                    tets.push(t);
                }
            }
        }
    }
    let mut face_counts: HashMap<[usize; 3], (usize, [usize; 3])> = HashMap::new();
    for t in &tets {
        for f in ref_tet_faces(t) {
            let key = ref_face_key(f);
            face_counts
                .entry(key)
                .and_modify(|e| e.0 += 1)
                .or_insert((1, f));
        }
    }
    let mut surface: Vec<[usize; 3]> = face_counts
        .into_values()
        .filter_map(|(count, f)| (count == 1).then_some(f))
        .collect();
    surface.sort_unstable();
    let tags: Vec<u32> = surface
        .iter()
        .map(|f| {
            let p = f.map(|i| points[i]);
            for axis in 0..3 {
                if p.iter().all(|q| q[axis] == 0.0) {
                    return (1 + 2 * axis) as u32;
                }
                if p.iter().all(|q| q[axis] == 1.0) {
                    return (2 + 2 * axis) as u32;
                }
            }
            0
        })
        .collect();
    (points, tets, surface, tags)
}

fn replicate_periodic_sites(
    sites: &[Point],
    weights: &[f64],
    periodic: [bool; 3],
) -> (Vec<Point>, Vec<f64>) {
    let mut shifts_per_axis = [vec![0i32], vec![0i32], vec![0i32]];
    for axis in 0..3 {
        if periodic[axis] {
            shifts_per_axis[axis] = vec![-1, 0, 1];
        }
    }
    let mut out_sites = Vec::new();
    let mut out_weights = Vec::new();
    for &sx in &shifts_per_axis[0] {
        for &sy in &shifts_per_axis[1] {
            for &sz in &shifts_per_axis[2] {
                for (&p, &w) in sites.iter().zip(weights) {
                    out_sites.push([p[0] + sx as f64, p[1] + sy as f64, p[2] + sz as f64]);
                    out_weights.push(w);
                }
            }
        }
    }
    (out_sites, out_weights)
}

#[derive(Debug, PartialEq)]
struct NaivePartition {
    points: Vec<Point>,
    tetrahedra: Vec<Tet>,
    regions: Vec<u32>,
    surface: Vec<[usize; 3]>,
    surface_parents: Vec<usize>,
}

/// Exact unoptimized brute-force reference matching the original algorithm.
fn naive_partition_images(
    points: &[Point],
    tetrahedra: &[Tet],
    surface: &[[usize; 3]],
    sites: &[Point],
    weights: &[f64],
    periodic: [bool; 3],
) -> NaivePartition {
    #[derive(Clone, Copy)]
    struct Vertex {
        point: Point,
        mask: u8,
    }
    struct Poly {
        vertices: Vec<Vertex>,
        faces: Vec<Vec<usize>>,
    }
    fn edges(face: &[usize]) -> impl Iterator<Item = (usize, usize)> + '_ {
        face.iter()
            .copied()
            .zip(face.iter().copied().cycle().skip(1))
    }
    fn support(tet: Tet, mask: u8) -> Vec<usize> {
        let mut ids: Vec<_> = (0..4)
            .filter(|i| mask & (1 << i) != 0)
            .map(|i| tet[i])
            .collect();
        ids.sort_unstable();
        ids
    }
    impl Poly {
        fn new(points: [Point; 4]) -> Self {
            Self {
                vertices: points
                    .into_iter()
                    .enumerate()
                    .map(|(i, point)| Vertex {
                        point,
                        mask: 1 << i,
                    })
                    .collect(),
                faces: ref_tet_faces(&[0, 1, 2, 3])
                    .map(|face| face.to_vec())
                    .to_vec(),
            }
        }
        fn clip(&mut self, plane: &impl Fn(Point) -> f64, eps: f64) -> bool {
            let d: Vec<_> = self.vertices.iter().map(|v| plane(v.point)).collect();
            if !self.faces.iter().flatten().any(|&i| d[i] < -eps) {
                return false;
            }
            if !self.faces.iter().flatten().any(|&i| d[i] > eps) {
                return true;
            }
            let mut cuts = HashMap::new();
            let mut rim = BTreeMap::new();
            let mut clipped = Vec::new();
            for face in &self.faces {
                let mut loop_ids = Vec::new();
                for (a, b) in edges(face) {
                    if d[a] <= eps {
                        loop_ids.push(a);
                    }
                    if (d[a] < -eps && d[b] > eps) || (d[b] < -eps && d[a] > eps) {
                        let i = *cuts.entry((a.min(b), a.max(b))).or_insert_with(|| {
                            let va = self.vertices[a];
                            let vb = self.vertices[b];
                            self.vertices.push(Vertex {
                                point: ref_lerp(va.point, vb.point, d[a] / (d[a] - d[b])),
                                mask: va.mask | vb.mask,
                            });
                            self.vertices.len() - 1
                        });
                        loop_ids.push(i);
                    }
                }
                if loop_ids.len() >= 3 {
                    let on = |i: usize| i >= d.len() || d[i].abs() <= eps;
                    for (a, b) in edges(&loop_ids) {
                        if on(a) && on(b) {
                            rim.insert(b, a);
                        }
                    }
                    clipped.push(loop_ids);
                }
            }
            let first = *rim.keys().next().unwrap();
            let mut cap = vec![first];
            let mut current = first;
            while let Some(next) = rim.remove(&current) {
                current = next;
                if current == first {
                    break;
                }
                cap.push(current);
            }
            assert!(current == first && rim.is_empty() && cap.len() >= 3);
            clipped.push(cap);
            self.faces = clipped;
            true
        }
    }

    let origin = points[tetrahedra[0][0]];
    let scale = tetrahedra
        .iter()
        .flatten()
        .map(|&i| {
            let v = sub(points[i], origin);
            dot(v, v)
        })
        .fold(0., f64::max);
    let norm_weights: Vec<_> = weights.iter().map(|w| w - weights[0]).collect();
    let eps = scale * 128. * f64::EPSILON;
    let power = |i: usize, p: Point| -> f64 {
        let v = sub(p, sites[i]);
        dot(v, v) - norm_weights[i]
    };
    let boundary: HashMap<[usize; 3], usize> = surface
        .iter()
        .enumerate()
        .map(|(i, &f)| (ref_face_key(f), i))
        .collect();
    let mut nodes: HashMap<(Vec<usize>, Vec<usize>), usize> = HashMap::new();
    let mut out_points = points.to_vec();
    let mut out_tets = Vec::new();
    let mut out_regions = Vec::new();
    let mut out_surface = Vec::new();
    let mut out_surface_parents = Vec::new();

    for &tet in tetrahedra {
        let pts = tet.map(|i| out_points[i]);
        let scores: Vec<_> = (0..sites.len()).map(|i| pts.map(|p| power(i, p))).collect();
        let winners: [usize; 4] = std::array::from_fn(|k| {
            (0..scores.len())
                .min_by(|&a, &b| scores[a][k].total_cmp(&scores[b][k]))
                .unwrap()
        });
        let candidates: Vec<_> = (0..scores.len())
            .filter(|&i| {
                !winners
                    .iter()
                    .any(|&j| (0..4).all(|k| scores[j][k] + eps * 4. < scores[i][k]))
            })
            .collect();
        'grain: for &owner in &candidates {
            let mut poly = Poly::new(pts);
            for &j in &candidates {
                if owner != j && !poly.clip(&|p| power(owner, p) - power(j, p), eps) {
                    continue 'grain;
                }
            }
            let mut ids = vec![usize::MAX; poly.vertices.len()];
            for &i in poly.faces.iter().flatten() {
                if ids[i] != usize::MAX {
                    continue;
                }
                let v = poly.vertices[i];
                let simplex = support(tet, v.mask);
                ids[i] = if simplex.len() == 1 {
                    simplex[0]
                } else {
                    let level = power(owner, v.point);
                    let tied: Vec<_> = candidates
                        .iter()
                        .copied()
                        .filter(|&j| (power(j, v.point) - level).abs() <= eps * 4.)
                        .collect();
                    assert!(tied.len() >= simplex.len());
                    *nodes.entry((simplex, tied)).or_insert_with(|| {
                        out_points.push(v.point);
                        out_points.len() - 1
                    })
                };
            }
            let rank = |i: usize| {
                if periodic.contains(&true) {
                    dot(out_points[i], [1., 2_f64.sqrt(), 3_f64.sqrt()])
                } else {
                    i as f64
                }
            };
            let compare = |a: usize, b: usize| rank(a).total_cmp(&rank(b)).then(a.cmp(&b));
            let apex = ids
                .iter()
                .copied()
                .filter(|&i| i != usize::MAX)
                .min_by(|&a, &b| compare(a, b))
                .unwrap();
            for face in poly.faces {
                let mask = face.iter().fold(0, |m, &i| m | poly.vertices[i].mask);
                let parent = if mask.count_ones() == 3 {
                    let key: [usize; 3] = support(tet, mask).try_into().unwrap();
                    boundary.get(&key).copied()
                } else {
                    None
                };
                let mut ring: Vec<_> = face.iter().map(|&i| ids[i]).collect();
                let start = ring
                    .iter()
                    .enumerate()
                    .min_by(|a, b| compare(*a.1, *b.1))
                    .unwrap()
                    .0;
                ring.rotate_left(start);
                for edge in ring[1..].windows(2) {
                    let tri = [ring[0], edge[0], edge[1]];
                    if let Some(parent) = parent {
                        out_surface.push(tri);
                        out_surface_parents.push(parent);
                    }
                    if ring[0] != apex {
                        out_tets.push([apex, tri[0], tri[1], tri[2]]);
                        out_regions.push(owner as u32);
                    }
                }
            }
        }
    }
    NaivePartition {
        points: out_points,
        tetrahedra: out_tets,
        regions: out_regions,
        surface: out_surface,
        surface_parents: out_surface_parents,
    }
}

fn assert_bit_exact(actual: &Partition, expected: &NaivePartition) {
    assert_eq!(actual.points.len(), expected.points.len(), "points len");
    for (i, (a, b)) in actual.points.iter().zip(&expected.points).enumerate() {
        for k in 0..3 {
            assert_eq!(
                a[k].to_bits(),
                b[k].to_bits(),
                "point {i}[{k}] mismatch: {a:?} vs {b:?}"
            );
        }
    }
    assert_eq!(actual.tetrahedra, expected.tetrahedra, "tetrahedra");
    assert_eq!(actual.regions, expected.regions, "regions");
    assert_eq!(actual.surface, expected.surface, "surface");
    assert_eq!(
        actual.surface_parents, expected.surface_parents,
        "surface_parents"
    );
}

#[test]
fn differential_bit_exact_nonperiodic_weighted_and_edge_cases() {
    let (points, tets, surface, _) = periodic_cube_mesh(5);
    let mut rng = Rng::new(0x1234_5678_9abc_def0);

    // 1. Random weighted sites including empty grains, huge weights, negative weights, and outliers.
    let mut sites: Vec<Point> = (0..48).map(|_| rng.point_unit()).collect();
    let mut weights: Vec<f64> = (0..48).map(|_| (rng.f64() - 0.5) * 0.12).collect();
    // Add an outlier far away and an empty site with very negative weight.
    sites.push([1e4, -2e4, 3e4]);
    weights.push(0.0);
    sites.push([0.5, 0.5, 0.5]);
    weights.push(-50.0);
    // Add a site strictly interior to a tet that wins no corner of a coarse tet.
    sites.push([0.11, 0.12, 0.13]);
    weights.push(-0.001);

    let actual = partition(&points, &tets, &surface, &sites, &weights).unwrap();
    let expected = naive_partition_images(&points, &tets, &surface, &sites, &weights, [false; 3]);
    assert_bit_exact(&actual, &expected);

    // Verify total volume conservation.
    let total_vol6: f64 = actual
        .tetrahedra
        .iter()
        .map(|t| determinant(t.map(|i| actual.points[i])))
        .sum();
    assert!((total_vol6 - 6.0).abs() < 1e-12);

    // 2. Exact power ties on regular grid sites (4-way and 8-way junctions) + signed zero centers.
    let mut tie_sites = Vec::new();
    let mut tie_weights = Vec::new();
    for iz in 0..3 {
        for iy in 0..3 {
            for ix in 0..3 {
                tie_sites.push([
                    if ix == 0 { -0.0 } else { ix as f64 * 0.5 },
                    iy as f64 * 0.5,
                    iz as f64 * 0.5,
                ]);
                tie_weights.push(if (ix + iy + iz) % 2 == 0 { 0.02 } else { 0.0 });
            }
        }
    }
    let actual_tie = partition(&points, &tets, &surface, &tie_sites, &tie_weights).unwrap();
    let expected_tie = naive_partition_images(
        &points,
        &tets,
        &surface,
        &tie_sites,
        &tie_weights,
        [false; 3],
    );
    assert_bit_exact(&actual_tie, &expected_tie);

    // 3. Rejects duplicate sites including +0.0 vs -0.0.
    assert!(
        partition(
            &POINTS,
            &TET,
            &FACES,
            &[[0.0, 0.0, 0.0], [-0.0, 0.0, 0.0]],
            &[0.0, 0.0]
        )
        .is_err()
    );
}

#[test]
fn differential_bit_exact_periodic_weighted() {
    let (points, tets, surface, _) = periodic_cube_mesh(4);
    let mut rng = Rng::new(0xfeed_face_cafe_babe);
    let base_sites: Vec<Point> = (0..18).map(|_| rng.point_unit()).collect();
    let base_weights: Vec<f64> = (0..18).map(|_| (rng.f64() - 0.5) * 0.08).collect();

    for periodic in [
        [true, false, false],
        [true, true, false],
        [true, true, true],
    ] {
        let (rep_sites, rep_weights) =
            replicate_periodic_sites(&base_sites, &base_weights, periodic);
        let actual =
            partition_images(&points, &tets, &surface, &rep_sites, &rep_weights, periodic).unwrap();
        let expected =
            naive_partition_images(&points, &tets, &surface, &rep_sites, &rep_weights, periodic);
        assert_bit_exact(&actual, &expected);
        let pairs = actual.periodic_pairs().unwrap();
        for axis in 0..3 {
            if periodic[axis] {
                assert!(!pairs[axis].is_empty());
            } else {
                assert!(pairs[axis].is_empty());
            }
        }
    }
}

#[test]
fn differential_bit_exact_near_eps_and_interior_clipping() {
    // Stress-test a site that wins NO corner of [0,1]^3 tetrahedron yet clips its interior,
    // plus sites right around the 4*eps power boundary.
    let (points, tets, surface, _) = periodic_cube_mesh(3);
    let sites = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
        // Center site with weight tuned to barely clip interior of center tets.
        [0.5, 0.5, 0.5],
        // Almost-degenerate distant weight-matched site.
        [0.5, 0.5, 0.5 + 1e-7],
        [0.25, 0.25, 0.25],
        [0.75, 0.75, 0.75],
    ];
    let weights = vec![0.0, 0.0, 0.0, 0.0, 0.0, -0.45, -0.45 + 1e-12, -0.1, 0.15];
    let actual = partition(&points, &tets, &surface, &sites, &weights).unwrap();
    let expected = naive_partition_images(&points, &tets, &surface, &sites, &weights, [false; 3]);
    assert_bit_exact(&actual, &expected);
}

#[test]
fn differential_bit_exact_parallel_weighted_and_periodic() {
    // 7^3 * 6 = 2,058 tets (>= PARALLEL_TET_THRESHOLD), exercising the parallel chunk path.
    let (points, tets, surface, _) = periodic_cube_mesh(7);
    let mut rng = Rng::new(0x9e37_79b9_7f4a_7c15);
    let mut base_sites: Vec<Point> = (0..40).map(|_| rng.point_unit()).collect();
    let mut base_weights: Vec<f64> = (0..40).map(|_| (rng.f64() - 0.5) * 0.1).collect();
    // Include an empty negative-weight site and a distant outlier site.
    base_sites.push([0.42, 0.37, 0.61]);
    base_weights.push(-10.0);
    base_sites.push([500.0, -500.0, 250.0]);
    base_weights.push(0.0);

    let actual_np = partition(&points, &tets, &surface, &base_sites, &base_weights).unwrap();
    let expected_np = naive_partition_images(
        &points,
        &tets,
        &surface,
        &base_sites,
        &base_weights,
        [false; 3],
    );
    assert_bit_exact(&actual_np, &expected_np);

    let periodic = [true, true, true];
    let (rep_sites, rep_weights) =
        replicate_periodic_sites(&base_sites[..24], &base_weights[..24], periodic);
    let actual_per =
        partition_images(&points, &tets, &surface, &rep_sites, &rep_weights, periodic).unwrap();
    let expected_per =
        naive_partition_images(&points, &tets, &surface, &rep_sites, &rep_weights, periodic);
    assert_bit_exact(&actual_per, &expected_per);
    assert!(
        actual_per
            .periodic_pairs()
            .unwrap()
            .iter()
            .all(|p| !p.is_empty())
    );

    // Reject duplicate surface faces, out-of-bounds surface vertices, and nonmanifold/bad-orientation tets.
    let mut dup_surface = surface.clone();
    dup_surface[0] = dup_surface[1];
    assert!(
        partition(
            &points,
            &tets,
            &dup_surface,
            &base_sites[..2],
            &base_weights[..2]
        )
        .is_err()
    );

    let mut oob_surface = surface.clone();
    oob_surface[0][0] = points.len() + 5;
    assert!(
        partition(
            &points,
            &tets,
            &oob_surface,
            &base_sites[..2],
            &base_weights[..2]
        )
        .is_err()
    );

    let mut bad_tets = tets.clone();
    bad_tets.push(tets[0]);
    assert!(
        partition(
            &points,
            &bad_tets,
            &surface,
            &base_sites[..2],
            &base_weights[..2]
        )
        .is_err()
    );
}

#[test]
fn differential_bit_exact_periodic_gyroid() {
    let mesh = generate_gyroid(GyroidOptions {
        resolution: 24,
        threads: 1,
        ..GyroidOptions::default()
    })
    .unwrap();
    let mut rng = Rng::new(0xdead_beef_0000_0042);
    let base_sites: Vec<Point> = (0..10).map(|_| rng.point_unit()).collect();
    let base_weights: Vec<f64> = (0..10).map(|_| (rng.f64() - 0.5) * 0.05).collect();
    let periodic = [true, true, true];
    let (rep_sites, rep_weights) = replicate_periodic_sites(&base_sites, &base_weights, periodic);
    let actual = partition_images(
        &mesh.points,
        &mesh.tets,
        &mesh.surface,
        &rep_sites,
        &rep_weights,
        periodic,
    )
    .unwrap();
    let expected = naive_partition_images(
        &mesh.points,
        &mesh.tets,
        &mesh.surface,
        &rep_sites,
        &rep_weights,
        periodic,
    );
    assert_bit_exact(&actual, &expected);
    assert!(
        actual
            .periodic_pairs()
            .unwrap()
            .iter()
            .all(|p| !p.is_empty())
    );
}

fn quality_summary(m: &Partition, threshold: f64) -> (f64, usize, f64) {
    let mut min_q = f64::INFINITY;
    let mut poor = 0usize;
    let mut vol6 = 0.0;
    for t in &m.tetrahedra {
        let p = t.map(|i| m.points[i]);
        let q = quality(p);
        if q < min_q {
            min_q = q;
        }
        if q < threshold {
            poor += 1;
        }
        vol6 += determinant(p);
    }
    (min_q, poor, vol6)
}

#[test]
fn improve_preserves_invariants_on_weighted_and_periodic_meshes() {
    let (points, tets, surface, tags) = periodic_cube_mesh(5);
    let mut rng = Rng::new(0x7777_8888_9999_aaaa);
    let base_sites: Vec<Point> = (0..16).map(|_| rng.point_unit()).collect();
    let base_weights: Vec<f64> = (0..16).map(|_| (rng.f64() - 0.5) * 0.04).collect();

    // Non-periodic improve, improve_diagonals, improve_targeted
    let base = partition(&points, &tets, &surface, &base_sites, &base_weights).unwrap();
    let (q0, poor0, vol0) = quality_summary(&base, 0.2);

    let mut diag = base.clone();
    diag.improve_diagonals(0.2).unwrap();
    let (qd, poord, vold) = quality_summary(&diag, 0.2);
    assert!((vold - vol0).abs() < 1e-12);
    assert!(qd >= q0 - 1e-12);
    assert!(poord <= poor0);
    assert_eq!(diag.points, base.points);
    assert_eq!(diag.surface, base.surface);

    let mut imp = base.clone();
    imp.improve(&tags, 0.01).unwrap();
    let (_, _, voli) = quality_summary(&imp, 0.2);
    assert!((voli - vol0).abs() < 1e-11);

    let mut targ = base.clone();
    targ.improve_targeted(&tags, 0.01, 0.2).unwrap();
    let (qt, poort, volt) = quality_summary(&targ, 0.2);
    assert!((volt - vol0).abs() < 1e-11);
    assert!(qt >= q0);
    assert!(poort <= poor0);

    // Periodic improve_targeted
    let periodic = [true, true, true];
    let (rep_sites, rep_weights) = replicate_periodic_sites(&base_sites, &base_weights, periodic);
    let mut p_mesh =
        partition_images(&points, &tets, &surface, &rep_sites, &rep_weights, periodic).unwrap();
    let (pq0, ppoor0, pvol0) = quality_summary(&p_mesh, 0.2);
    p_mesh.improve_targeted(&tags, 0.01, 0.2).unwrap();
    let (pqt, ppoort, pvolt) = quality_summary(&p_mesh, 0.2);
    assert!((pvolt - pvol0).abs() < 1e-11);
    assert!(pqt >= pq0);
    assert!(ppoort <= ppoor0);
    assert!(
        p_mesh
            .periodic_pairs()
            .unwrap()
            .iter()
            .all(|p| !p.is_empty())
    );

    // Single-site uncut mesh and far-from-origin shifted mesh with improvement.
    let single = partition(&points, &tets, &surface, &[[0.5, 0.5, 0.5]], &[0.0]).unwrap();
    let expected_single = naive_partition_images(
        &points,
        &tets,
        &surface,
        &[[0.5, 0.5, 0.5]],
        &[0.0],
        [false; 3],
    );
    assert_bit_exact(&single, &expected_single);

    let shift = [17.0, -23.0, 31.0];
    let shifted_pts: Vec<Point> = points
        .iter()
        .map(|p| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]])
        .collect();
    let shifted_sites: Vec<Point> = base_sites[..8]
        .iter()
        .map(|p| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]])
        .collect();
    let mut shifted = partition(
        &shifted_pts,
        &tets,
        &surface,
        &shifted_sites,
        &base_weights[..8],
    )
    .unwrap();
    let expected_shifted = naive_partition_images(
        &shifted_pts,
        &tets,
        &surface,
        &shifted_sites,
        &base_weights[..8],
        [false; 3],
    );
    assert_bit_exact(&shifted, &expected_shifted);
    shifted.improve_targeted(&tags, 0.01, 0.2).unwrap();
    let (_, _, sv) = quality_summary(&shifted, 0.2);
    assert!((sv - 6.0).abs() < 1e-10);
}

#[test]
#[ignore = "release performance benchmark; run with --release -- --ignored --nocapture"]
fn bench_laguerre_partition_and_improve() {
    fn median_ms(mut times: Vec<f64>) -> f64 {
        times.sort_by(f64::total_cmp);
        times[times.len() / 2]
    }

    let (pts16, tets16, surf16, tags16) = periodic_cube_mesh(16); // 24,576 tets
    let (pts20, tets20, surf20, tags20) = periodic_cube_mesh(20); // 48,000 tets
    let gyroid = generate_gyroid(GyroidOptions {
        resolution: 24,
        threads: 1,
        ..GyroidOptions::default()
    })
    .unwrap();
    let gyroid_tags = vec![0u32; gyroid.surface.len()];

    eprintln!(
        "Meshes: cube16={} tets ({} pts), cube20={} tets ({} pts), gyroid24={} tets ({} pts)",
        tets16.len(),
        pts16.len(),
        tets20.len(),
        pts20.len(),
        gyroid.tets.len(),
        gyroid.points.len()
    );

    let make_sites = |seed: u64, count: usize| {
        let mut rng = Rng::new(seed);
        let sites: Vec<Point> = (0..count).map(|_| rng.point_unit()).collect();
        let scale = (1.0 / count as f64).powf(2.0 / 3.0) * 0.15;
        let weights: Vec<f64> = (0..count).map(|_| (rng.f64() - 0.5) * scale).collect();
        (sites, weights)
    };

    // 1. Partition-only scaling benchmarks (non-periodic & 3D periodic)
    eprintln!("--- Partition scaling ---");
    for (label, pts, tets, surf, n_sites, periodic, repeats) in [
        (
            "cube16_24k_64sites_nonper",
            &pts16,
            &tets16,
            &surf16,
            64,
            false,
            3,
        ),
        (
            "cube16_24k_256sites_nonper",
            &pts16,
            &tets16,
            &surf16,
            256,
            false,
            3,
        ),
        (
            "cube16_24k_1000sites_nonper",
            &pts16,
            &tets16,
            &surf16,
            1000,
            false,
            3,
        ),
        (
            "cube20_48k_256sites_nonper",
            &pts20,
            &tets20,
            &surf20,
            256,
            false,
            3,
        ),
        (
            "cube20_48k_1000sites_nonper",
            &pts20,
            &tets20,
            &surf20,
            1000,
            false,
            3,
        ),
        (
            "cube16_24k_64sites_per3d_1728img",
            &pts16,
            &tets16,
            &surf16,
            64,
            true,
            3,
        ),
        (
            "cube16_24k_256sites_per3d_6912img",
            &pts16,
            &tets16,
            &surf16,
            256,
            true,
            2,
        ),
        (
            "cube16_24k_1000sites_per3d_27000img",
            &pts16,
            &tets16,
            &surf16,
            1000,
            true,
            1,
        ),
        (
            "gyroid24_70k_64sites_per3d_1728img",
            &gyroid.points,
            &gyroid.tets,
            &gyroid.surface,
            64,
            true,
            2,
        ),
    ] {
        let (base_sites, base_weights) = make_sites(1000 + n_sites as u64, n_sites);
        let (sites, weights) = if periodic {
            replicate_periodic_sites(&base_sites, &base_weights, [true; 3])
        } else {
            (base_sites, base_weights)
        };
        let mut times = Vec::with_capacity(repeats);
        let mut last = None;
        for _ in 0..repeats {
            let t0 = Instant::now();
            let part = partition_images(pts, tets, surf, &sites, &weights, [periodic; 3]).unwrap();
            times.push(t0.elapsed().as_secs_f64() * 1e3);
            last = Some(part);
        }
        let p = last.unwrap();
        let (qp, pp, vol6) = quality_summary(&p, 0.2);
        eprintln!(
            "{label}: median={:.2}ms (min={:.2}ms, max={:.2}ms, reps={repeats}) | out_tets={} pts={} min_q={:.4} poor={} vol6={:.6}",
            median_ms(times.clone()),
            times.iter().copied().fold(f64::INFINITY, f64::min),
            times.iter().copied().fold(0.0, f64::max),
            p.tetrahedra.len(),
            p.points.len(),
            qp,
            pp,
            vol6,
        );
    }

    // 2. Improvement benchmarks (improve, improve_diagonals, improve_targeted)
    eprintln!("--- Improve benchmarks ---");
    for (label, pts, tets, surf, tags, n_sites, periodic) in [
        (
            "cube16_24k_64sites_nonper",
            &pts16,
            &tets16,
            &surf16,
            &tags16,
            64,
            false,
        ),
        (
            "cube16_24k_256sites_nonper",
            &pts16,
            &tets16,
            &surf16,
            &tags16,
            256,
            false,
        ),
        (
            "cube16_24k_64sites_per3d_1728img",
            &pts16,
            &tets16,
            &surf16,
            &tags16,
            64,
            true,
        ),
        (
            "gyroid24_70k_16sites_per3d_432img",
            &gyroid.points,
            &gyroid.tets,
            &gyroid.surface,
            &gyroid_tags,
            16,
            true,
        ),
    ] {
        let (base_sites, base_weights) = make_sites(2000 + n_sites as u64, n_sites);
        let (sites, weights) = if periodic {
            replicate_periodic_sites(&base_sites, &base_weights, [true; 3])
        } else {
            (base_sites, base_weights)
        };
        let part = partition_images(pts, tets, surf, &sites, &weights, [periodic; 3]).unwrap();

        let mut m_diag = part.clone();
        let td = Instant::now();
        m_diag.improve_diagonals(0.2).unwrap();
        let diag_ms = td.elapsed().as_secs_f64() * 1e3;
        let (qd, pd, _) = quality_summary(&m_diag, 0.2);

        let mut m_imp = part.clone();
        let ti = Instant::now();
        m_imp.improve(tags, 0.01).unwrap();
        let imp_ms = ti.elapsed().as_secs_f64() * 1e3;
        let (qi, pi, _) = quality_summary(&m_imp, 0.2);

        let mut m_targ = part.clone();
        let tt = Instant::now();
        m_targ.improve_targeted(tags, 0.01, 0.2).unwrap();
        let targ_ms = tt.elapsed().as_secs_f64() * 1e3;
        let (qt, pt, _) = quality_summary(&m_targ, 0.2);

        eprintln!(
            "{label}: in_tets={} | diag={:.2}ms (tets={}, min_q={:.4}, poor={}) | improve={:.2}ms (tets={}, min_q={:.4}, poor={}) | targeted={:.2}ms (tets={}, min_q={:.4}, poor={})",
            part.tetrahedra.len(),
            diag_ms,
            m_diag.tetrahedra.len(),
            qd,
            pd,
            imp_ms,
            m_imp.tetrahedra.len(),
            qi,
            pi,
            targ_ms,
            m_targ.tetrahedra.len(),
            qt,
            pt,
        );
    }
    let _ = (&pts20, &tets20, &surf20, &tags20);
}
