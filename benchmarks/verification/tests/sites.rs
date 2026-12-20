// Match the Schwarz band generator and grid in the Delaunay study.
use meshers_core::{Point, delaunay::Triangulation, field};
use std::f64::consts::TAU;

fn main() {
    let shape = std::env::args().nth(1).unwrap();
    let mut state = 5719_u64;
    let mut sites: Vec<Point> = (0..8)
        .map(|i| std::array::from_fn(|k| ((i >> k) & 1) as f64))
        .collect();
    while sites.len() < 1024 {
        let p: Point = std::array::from_fn(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as f64 / u32::MAX as f64
        });
        let value = match shape.as_str() {
            "schwarz" => p.iter().map(|x| (TAU * x).cos()).sum::<f64>(),
            "gyroid" => field(p),
            _ => panic!("unknown shape"),
        };
        if value.abs() <= 0.1 {
            sites.push(p);
        }
    }
    for p in &mut sites {
        *p = p.map(|x| (x * 2f64.powi(40)).round());
    }
    let hull = Triangulation::parallel_with_hints(&sites, 1, 12 * sites.len(), &[]).unwrap();
    eprintln!("{shape} cells {}", hull.cells().len());
}
