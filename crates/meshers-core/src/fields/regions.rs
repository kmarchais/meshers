//! Regions of a tetrahedral mesh of a particle packing, and the faces between them.
//!
//! The mesh of a packing is one conforming mesh: overlapping particles share their
//! nodes. A region is the set of cells attributed to one particle, and an interface
//! is the set of cell faces between two regions. Interfaces therefore follow cell
//! faces; they are not cut along the exact surface where two particle fields are equal.
use super::particles::{NO_PARTICLE, ParticleSet};
use crate::{MeshingError, Point};
use std::collections::HashMap;

/// Region of a cell that belongs to no particle.
pub const NO_REGION: u32 = NO_PARTICLE;

/// Faces of a positively oriented tetrahedron, counter-clockwise seen from outside.
/// Face `i` is opposite corner `i`.
const FACES: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

fn invalid(message: &str) -> MeshingError {
    MeshingError::InvalidOptions(message.into())
}

/// Give each tetrahedron the id of the particle whose field is lowest at the
/// centroid of its four corners. Particles that share an id are one body: their
/// cells get the same region, so [`interface_faces`] puts no face between them.
///
/// A cell gets [`NO_REGION`] when that lowest field exceeds `outside`, or when no
/// particle is within the reach of the set. Use `f64::INFINITY` for a mesh of the
/// particles themselves, where a centroid slightly outside the curved wall still
/// belongs to its particle, and `0.` to label by the sign of the field.
pub fn label_regions(
    points: &[Point],
    tets: &[[usize; 4]],
    particles: &ParticleSet,
    outside: f64,
) -> Result<Vec<u32>, MeshingError> {
    if outside.is_nan() {
        return Err(invalid("the outside threshold must not be NaN"));
    }
    if tets.iter().flatten().any(|&v| v >= points.len()) {
        return Err(invalid("tetrahedron index out of range"));
    }
    Ok(tets
        .iter()
        .map(|tet| {
            let corners = tet.map(|v| points[v]);
            let centroid: Point = std::array::from_fn(|k| {
                0.25 * (corners[0][k] + corners[1][k] + corners[2][k] + corners[3][k])
            });
            let (value, id) = particles.nearest(centroid);
            if value <= outside { id } else { NO_REGION }
        })
        .collect())
}

/// A face shared by two tetrahedra of different regions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct InterfaceFace {
    /// Corner nodes. With positively oriented tetrahedra the normal points from
    /// the first region into the second.
    pub nodes: [usize; 3],
    /// Regions on the two sides, lower id first.
    pub regions: [u32; 2],
}

/// Faces shared by two tetrahedra whose regions differ, in the order of the second
/// tetrahedron that holds them. `regions` has one entry per tetrahedron.
///
/// Supply one list of [low, high] node pairs per periodic axis, or an empty
/// slice. Match physical faces first. A seam match must translate all three
/// corners along the same axis. Output nodes belong to the lower region.
pub fn interface_faces(
    tets: &[[usize; 4]],
    regions: &[u32],
    periodic_pairs: &[Vec<[usize; 2]>],
) -> Result<Vec<InterfaceFace>, MeshingError> {
    if regions.len() != tets.len() {
        return Err(invalid("one region per tetrahedron is required"));
    }
    let mut open = HashMap::<[usize; 3], (usize, usize), foldhash::fast::RandomState>::default();
    let mut interfaces = Vec::new();
    let mut record = |a: (usize, usize), b: (usize, usize)| {
        let ((cell, local), (other, _)) = if regions[a.0] < regions[b.0] {
            (a, b)
        } else {
            (b, a)
        };
        if regions[cell] != regions[other] {
            interfaces.push((
                a.max(b),
                InterfaceFace {
                    nodes: FACES[local].map(|i| tets[cell][i]),
                    regions: [regions[cell], regions[other]],
                },
            ));
        }
    };
    for (cell, tet) in tets.iter().enumerate() {
        for (local, face) in FACES.iter().enumerate() {
            let mut key = face.map(|i| tet[i]);
            key.sort_unstable();
            if let Some(other) = open.remove(&key) {
                record((cell, local), other);
            } else {
                open.insert(key, (cell, local));
            }
        }
    }
    for axis in periodic_pairs.iter().filter(|axis| !axis.is_empty()) {
        let mut images = HashMap::new();
        let mut high = std::collections::HashSet::new();
        for &[a, b] in axis {
            if a == b
                || images.insert(a, b).is_some()
                || !high.insert(b)
                || images.contains_key(&b)
                || high.contains(&a)
            {
                return Err(invalid("periodic pairs must be disjoint within each axis"));
            }
        }
        for (&key, &owner) in &open {
            if let [Some(&a), Some(&b), Some(&c)] = key.map(|v| images.get(&v)) {
                let mut image = [a, b, c];
                image.sort_unstable();
                if let Some(&other) = open.get(&image) {
                    record(owner, other);
                }
            }
        }
    }
    if !periodic_pairs.is_empty() {
        interfaces.sort_unstable_by_key(|&(key, _)| key);
    }
    Ok(interfaces.into_iter().map(|(_, face)| face).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fields::ParticleSetBuilder;
    use crate::implicit::ScalarField;
    use crate::{cross, determinant, norm, sub};

    /// A box of cubes of side `h`, each split into six tetrahedra along its main
    /// diagonal (Kuhn subdivision). Cube faces are split the same way on both
    /// sides, so the mesh is conforming and every grid plane is a set of faces.
    fn kuhn_mesh(lower: Point, cells: [usize; 3], h: f64) -> (Vec<Point>, Vec<[usize; 4]>) {
        let node = |i: usize, j: usize, k: usize| (i * (cells[1] + 1) + j) * (cells[2] + 1) + k;
        let mut points = Vec::new();
        for i in 0..=cells[0] {
            for j in 0..=cells[1] {
                for k in 0..=cells[2] {
                    points.push([
                        lower[0] + i as f64 * h,
                        lower[1] + j as f64 * h,
                        lower[2] + k as f64 * h,
                    ]);
                }
            }
        }
        let orders = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        let mut tets = Vec::new();
        for i in 0..cells[0] {
            for j in 0..cells[1] {
                for k in 0..cells[2] {
                    for order in orders {
                        let mut corner = [i, j, k];
                        let mut tet = [node(i, j, k); 4];
                        for (step, axis) in order.into_iter().enumerate() {
                            corner[axis] += 1;
                            tet[step + 1] = node(corner[0], corner[1], corner[2]);
                        }
                        if determinant(tet.map(|v| points[v])) < 0. {
                            tet.swap(2, 3);
                        }
                        tets.push(tet);
                    }
                }
            }
        }
        (points, tets)
    }

    fn area(points: &[Point], nodes: [usize; 3]) -> f64 {
        let [a, b, c] = nodes.map(|v| points[v]);
        0.5 * norm(cross(sub(b, a), sub(c, a)))
    }

    #[test]
    fn faces_are_outward_for_a_positive_tetrahedron() {
        let p = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
        assert!(determinant(p) > 0.);
        for (opposite, face) in FACES.iter().enumerate() {
            assert!(!face.contains(&opposite));
            let [a, b, c] = face.map(|i| p[i]);
            let normal = cross(sub(b, a), sub(c, a));
            assert!(crate::dot(normal, sub(p[opposite], a)) < 0.);
        }
    }

    #[test]
    fn two_tetrahedra_share_one_oriented_interface() {
        // Two positive tetrahedra on either side of the plane z = 0.
        let points = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0., 0., -1.],
        ];
        let tets = [[0, 1, 2, 3], [0, 2, 1, 4]];
        assert!(tets.iter().all(|t| determinant(t.map(|v| points[v])) > 0.));
        assert!(interface_faces(&tets, &[5, 5], &[]).unwrap().is_empty());
        for (regions, upward) in [([2, 9], false), ([9, 2], true), ([NO_REGION, 0], true)] {
            let faces = interface_faces(&tets, &regions, &[]).unwrap();
            assert_eq!(faces.len(), 1);
            let face = faces[0];
            let low = regions[0].min(regions[1]);
            assert_eq!(face.regions, [low, regions[0].max(regions[1])]);
            let mut sorted = face.nodes;
            sorted.sort_unstable();
            assert_eq!(sorted, [0, 1, 2]);
            // The normal leaves the lower region: the upper tetrahedron holds z > 0.
            let [a, b, c] = face.nodes.map(|v| points[v]);
            let normal = cross(sub(b, a), sub(c, a));
            assert_eq!(normal[2] > 0., upward, "{regions:?}");
        }
        assert!(interface_faces(&tets, &[1], &[]).is_err());
    }

    #[test]
    fn one_periodic_cube_keeps_all_twelve_interfaces() {
        let (_, tets) = kuhn_mesh([0.; 3], [1; 3], 1.);
        let axes: Vec<Vec<_>> = [1, 2, 4]
            .map(|bit| {
                (0..8)
                    .filter(|i| i & bit == 0)
                    .map(|i| [i, i | bit])
                    .collect()
            })
            .into();
        let regions = [0, 1, 2, 3, 4, 5];
        let faces = interface_faces(&tets, &regions, &axes).unwrap();
        assert_eq!(faces.len(), 12);
        assert!(faces.iter().all(|face| face.regions[0] < face.regions[1]));
        assert_eq!(
            interface_faces(&tets, &regions, &[vec![[0, usize::MAX]]])
                .unwrap()
                .len(),
            6
        );
        assert!(interface_faces(&tets, &regions, &[vec![[0, 1], [0, 2]]]).is_err());
    }

    #[test]
    fn regions_meeting_across_a_periodic_seam_share_its_faces() {
        // A periodic unit cube of n^3 Kuhn cubes: two slabs, x < 1/2 and x > 1/2,
        // meet on the plane x = 1/2 and on the seam x = 0 ~ x = 1.
        let n = 4;
        let h = 1. / n as f64;
        let (points, tets) = kuhn_mesh([0.; 3], [n; 3], h);
        let node = |i: usize, j: usize, k: usize| (i * (n + 1) + j) * (n + 1) + k;
        let mut pairs = [vec![], vec![], vec![]];
        for a in 0..=n {
            for b in 0..=n {
                pairs[0].push([node(0, a, b), node(n, a, b)]);
                pairs[1].push([node(a, 0, b), node(a, n, b)]);
                pairs[2].push([node(a, b, 0), node(a, b, n)]);
            }
        }

        let left: Vec<bool> = tets
            .iter()
            .map(|tet| tet.iter().map(|&v| points[v][0]).sum::<f64>() < 2.)
            .collect();
        let on_plane = |face: &InterfaceFace, x: f64| {
            face.nodes.iter().all(|&v| (points[v][0] - x).abs() < 1e-12)
        };
        let normal_x = |face: &InterfaceFace| {
            let [a, b, c] = face.nodes.map(|v| points[v]);
            cross(sub(b, a), sub(c, a))[0]
        };
        // The seam faces come from the cells of the lower region: at x = 0 when it
        // is the left slab, at x = 1 when it is the right one. Either way the normal
        // points from the lower region into the higher one.
        for (left_region, right_region, seam_x, seam_normal) in [(3, 7, 0., -1.), (7, 3, 1., 1.)] {
            let regions: Vec<u32> = left
                .iter()
                .map(|&l| if l { left_region } else { right_region })
                .collect();
            let middle_normal = if left_region < right_region { 1. } else { -1. };

            let plain = interface_faces(&tets, &regions, &[]).unwrap();
            assert_eq!(plain.len(), 2 * n * n);
            assert!(plain.iter().all(|face| on_plane(face, 0.5)));

            for links in [&pairs[..], &pairs[..1]] {
                let faces = interface_faces(&tets, &regions, links).unwrap();
                assert_eq!(faces.len(), 4 * n * n);
                let (mut middle, mut seam) = (0., 0.);
                for face in &faces {
                    assert_eq!(face.regions, [3, 7]);
                    let area = area(&points, face.nodes);
                    if on_plane(face, 0.5) {
                        assert!(normal_x(face) * middle_normal > 0., "{face:?}");
                        middle += area;
                    } else {
                        assert!(on_plane(face, seam_x), "{face:?}");
                        assert!(normal_x(face) * seam_normal > 0., "{face:?}");
                        seam += area;
                    }
                }
                assert!((middle - 1.).abs() < 1e-12 && (seam - 1.).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn overlapping_spheres_give_two_regions_and_one_lens() {
        // Equal spheres of radius r whose surfaces overlap by d along x.
        let (r, d) = (0.5, 0.3);
        let offset = r - 0.5 * d;
        let mut builder = ParticleSetBuilder::default();
        builder
            .add_spheres(&[[-offset, 0., 0.], [offset, 0., 0.]], &[r, r], None)
            .unwrap();
        let particles = builder.build().unwrap();
        // The grid plane of index 18 is the plane x = 0 between the spheres.
        let h = 0.05;
        let (points, all) = kuhn_mesh([-0.9, -0.55, -0.55], [36, 22, 22], h);
        let centroid = |tet: &[usize; 4]| -> Point {
            std::array::from_fn(|k| tet.iter().map(|&v| points[v][k]).sum::<f64>() / 4.)
        };
        // The cells of the union: a staircase boundary, which the interface does
        // not depend on.
        let tets: Vec<[usize; 4]> = all
            .into_iter()
            .filter(|tet| particles.value(centroid(tet)) < 0.)
            .collect();
        let regions = label_regions(&points, &tets, &particles, f64::INFINITY).unwrap();
        for (tet, &region) in tets.iter().zip(&regions) {
            assert_eq!(region, u32::from(centroid(tet)[0] > 0.));
        }
        assert!(regions.contains(&0) && regions.contains(&1));
        let faces = interface_faces(&tets, &regions, &[]).unwrap();
        assert!(!faces.is_empty());
        for face in &faces {
            assert_eq!(face.regions, [0, 1]);
            // Flat on the plane between the spheres, normal from region 0 to region 1.
            let [a, b, c] = face.nodes.map(|v| points[v]);
            assert!(a[0].abs() < 1e-12 && b[0].abs() < 1e-12 && c[0].abs() < 1e-12);
            assert!(cross(sub(b, a), sub(c, a))[0] > 0.);
        }
        // The lens is the disc of radius sqrt(r d - d^2 / 4) in that plane. A face
        // is kept when the cells on both sides are in the union, and their centroids
        // lie h / 4 off the plane, inside a slightly wider section of the nearer
        // sphere: the disc grows by about (r - d / 2) h / (2 a^2) = 7 % in area for
        // h = 0.05, plus the staircase of its rim. The tolerance is 15 %.
        let exact = std::f64::consts::PI * (r * d - d * d / 4.);
        let measured: f64 = faces.iter().map(|face| area(&points, face.nodes)).sum();
        assert!(
            (measured / exact - 1.).abs() < 0.15,
            "interface area {measured} against {exact}"
        );
        // One connected interface: faces linked through shared edges.
        let mut parent: Vec<usize> = (0..faces.len()).collect();
        fn root(parent: &mut [usize], mut i: usize) -> usize {
            while parent[i] != i {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            i
        }
        let mut edges: HashMap<[usize; 2], usize> = HashMap::new();
        for (index, face) in faces.iter().enumerate() {
            for i in 0..3 {
                let (a, b) = (face.nodes[i], face.nodes[(i + 1) % 3]);
                if let Some(&other) = edges.get(&[a.min(b), a.max(b)]) {
                    let (x, y) = (root(&mut parent, index), root(&mut parent, other));
                    parent[x] = y;
                } else {
                    edges.insert([a.min(b), a.max(b)], index);
                }
            }
        }
        let components = (0..faces.len())
            .filter(|&i| root(&mut parent, i) == i)
            .count();
        assert_eq!(components, 1);
    }

    #[test]
    fn a_clump_is_one_region_without_inner_interfaces() {
        // Spheres A and B share id 5 and overlap; B overlaps sphere C, id 2. All
        // radii are equal, so the crease between A and B is the plane x = -0.35 and
        // the one between B and C the plane x = 0.1, both grid planes below.
        let r = 0.3;
        let centers = [[-0.55, 0., 0.], [-0.15, 0., 0.], [0.35, 0., 0.]];
        let h = 0.05;
        let (points, all) = kuhn_mesh([-0.9, -0.35, -0.35], [32, 14, 14], h);
        let centroid = |tet: &[usize; 4]| -> Point {
            std::array::from_fn(|k| tet.iter().map(|&v| points[v][k]).sum::<f64>() / 4.)
        };
        let label = |ids: [u32; 3]| {
            let mut builder = ParticleSetBuilder::default();
            builder.add_spheres(&centers, &[r; 3], Some(&ids)).unwrap();
            let particles = builder.build().unwrap();
            let tets: Vec<[usize; 4]> = all
                .iter()
                .copied()
                .filter(|tet| particles.value(centroid(tet)) < 0.)
                .collect();
            let regions = label_regions(&points, &tets, &particles, f64::INFINITY).unwrap();
            let faces = interface_faces(&tets, &regions, &[]).unwrap();
            (regions, faces)
        };
        let on_plane = |face: &InterfaceFace, x: f64| {
            face.nodes.iter().all(|&v| (points[v][0] - x).abs() < 1e-12)
        };

        let (regions, faces) = label([5, 5, 2]);
        let mut distinct = regions.clone();
        distinct.sort_unstable();
        distinct.dedup();
        assert_eq!(distinct, [2, 5]);
        assert!(!faces.is_empty());
        for face in &faces {
            assert_eq!(face.regions, [2, 5]);
            assert!(on_plane(face, 0.1), "{face:?}");
        }

        // With three ids the crease inside the clump becomes an interface too.
        let (_, faces) = label([5, 6, 2]);
        assert!(
            faces
                .iter()
                .any(|face| face.regions == [5, 6] && on_plane(face, -0.35))
        );
        assert!(faces.iter().any(|face| face.regions == [2, 6]));
        assert!(!faces.iter().any(|face| face.regions == [2, 5]));
    }

    #[test]
    fn labels_follow_the_outside_threshold() {
        let mut builder = ParticleSetBuilder::default();
        builder.add_spheres(&[[0.; 3]], &[1.], Some(&[12])).unwrap();
        let particles = builder.build().unwrap();
        let points = [
            [0., 0., 0.],
            [0.1, 0., 0.],
            [0., 0.1, 0.],
            [0., 0., 0.1],
            // A cell just outside the wall, and one beyond the reach.
            [1.1, 0., 0.],
            [1.2, 0., 0.],
            [1.1, 0.1, 0.],
            [1.1, 0., 0.1],
            [5., 0., 0.],
            [5.1, 0., 0.],
            [5., 0.1, 0.],
            [5., 0., 0.1],
        ];
        let tets = [[0, 1, 2, 3], [4, 5, 6, 7], [8, 9, 10, 11]];
        let label = |outside: f64| label_regions(&points, &tets, &particles, outside).unwrap();
        assert_eq!(label(f64::INFINITY), vec![12, 12, NO_REGION]);
        assert_eq!(label(0.), vec![12, NO_REGION, NO_REGION]);
        assert_eq!(label(f64::NEG_INFINITY), vec![NO_REGION; 3]);
        assert!(label_regions(&points, &[[0, 1, 2, 12]], &particles, 0.).is_err());
        assert!(label_regions(&points, &tets, &particles, f64::NAN).is_err());
    }
}
