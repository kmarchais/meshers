use meshers_core::{fields::StrutField, implicit::ScalarField};

const X: [[f64; 3]; 2] = [[-1., 0., 0.], [1., 0., 0.]];
const Y: [[f64; 3]; 2] = [[0., -1., 0.], [0., 1., 0.]];

#[test]
fn radius_caps_and_saturation() {
    for blend in [0., 0.05, 0.2] {
        let field = StrutField::new(vec![X], 0.1, blend).unwrap();
        assert_eq!(field.lipschitz_bound(), Some(1.));
        assert!(field.value([f64::NAN, 0., 0.]).is_nan());
        assert!(field.value([0.3, 0.1, 0.]).abs() < 1e-14);
        assert!(field.value([1.1, 0., 0.]).abs() < 1e-14);
        assert!((field.value([0., 0.13, 0.]) - 0.03).abs() < 1e-14);
        assert_eq!(field.sample([3., 0., 0.]), (0.1f64.max(blend), [0.; 3]));
        assert_eq!(field.gradient([0., 0., 0.]), Some([0.; 3]));
        assert_eq!(field.gradient([0., 0., 0.1]), Some([0., 0., 1.]));
    }
}

#[test]
fn junction_uses_all_contributors_across_tree_leaves() {
    let mut segments = vec![X, Y];
    for i in 1..=15 {
        let z = i as f64;
        segments.push([[0., 0., z], [1., 1., z]]);
        segments.push([[0., 0., -z], [1., 1., -z]]);
    }
    let field = StrutField::new(segments, 0.1, 0.04).unwrap();
    assert_eq!(field.lipschitz_bound(), Some(32_f64.sqrt()));
    let (value, gradient) = field.sample([0., 0., 0.1]);
    let root = 2_f64.sqrt();
    assert!((value - 0.04 * (1. - root)).abs() < 1e-14);
    assert!((gradient[2] - root).abs() < 1e-14);
    let p = [0.08, 0.1, -0.05];
    for k in 0..3 {
        let mut a = p;
        let mut b = p;
        a[k] -= 1e-6;
        b[k] += 1e-6;
        assert!(((field.value(b) - field.value(a)) / 2e-6 - field.sample(p).1[k]).abs() < 1e-8);
    }
}

#[test]
fn invalid_networks_are_rejected() {
    for (r, b) in [(0., 0.), (1., -1.), (f64::INFINITY, 0.), (1., f64::NAN)] {
        assert!(StrutField::new(vec![X], r, b).is_err());
    }
    assert!(StrutField::new(vec![], 1., 0.).is_err());
    assert!(StrutField::new(vec![[[0.; 3]; 2]], 1., 0.).is_err());
    assert!(StrutField::new(vec![[[f64::NAN; 3], X[1]]], 1., 0.).is_err());
}

#[test]
fn isolated_strut_keeps_its_radius_at_large_blend_widths() {
    let field = StrutField::new(vec![X], 1., 1e16).unwrap();
    assert_eq!(field.sample([0., 0.5, 0.]), (-0.5, [0., 1., 0.]));
}
