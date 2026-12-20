use meshers_core::cad::{Annulus, annulus_surface, mesh_annulus};

#[test]
fn direct_annular_skin_matches_the_compacted_volume_boundary() {
    for (size, height, twist) in [(0.8, 0.4, 0.), (0.25, 4., 0.03), (0.7, 5., -0.07)] {
        let section = || Annulus {
            center: [4., 5., -3.],
            u: [0., 1., 0.],
            v: [0., 0., 1.],
            sweep: [height, 0., 0.],
            radii: [1., 2.],
            seam_angles: [0.2, 0.2 + twist],
            minimum_sectors: 24,
            wall_tags: [7, 11],
            cap_tags: [2, 3],
        };
        let volume = mesh_annulus(section(), size, 100000).unwrap();
        let skin = annulus_surface(section(), size, 100000).unwrap();
        assert_eq!(skin.patches, volume.boundary_tags);
        let mut ids = vec![usize::MAX; volume.mesh.points.len()];
        let mut points = Vec::new();
        let mut faces = volume.mesh.surface;
        for i in faces.iter_mut().flatten() {
            if ids[*i] == usize::MAX {
                ids[*i] = points.len();
                points.push(volume.mesh.points[*i]);
            }
            *i = ids[*i];
        }
        assert_eq!(skin.points, points);
        assert_eq!(skin.triangles, faces);
        let signed: f64 = faces
            .iter()
            .map(|t| {
                meshers_core::determinant([[0.; 3], points[t[0]], points[t[1]], points[t[2]]]) / 6.
            })
            .sum();
        assert!((signed - volume.volume).abs() < 1e-10);
        assert!((signed / (3. * height * std::f64::consts::PI) - 1.).abs() < 0.012);
        assert!(annulus_surface(section(), size, 1).is_err());
    }
}
