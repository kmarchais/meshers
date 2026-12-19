//! Experimental fixed-boundary Delaunay pass for the Schwarz P study.
//! Input and output use little-endian f64 coordinates and u64 vertex indices.
use meshers_core::{Point, Tet, delaunay::Triangulation};
use std::fs;
use std::path::Path;
use std::time::Instant;

#[path = "schwarz_delaunay/regions.rs"]
mod regions;
use regions::{read, select};

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let dir = Path::new(&args[1]);
    let threads: usize = args[2].parse().unwrap();
    let p: Vec<Point> = read(&dir.join("points.bin"))
        .into_iter()
        .map(|r| r.map(f64::from_bits))
        .collect();
    let old: Vec<Tet> = read(&dir.join("tets.bin"))
        .into_iter()
        .map(|r| r.map(|i| usize::try_from(i).unwrap()))
        .collect();
    let order: Vec<_> = read::<1>(&dir.join("order.bin"))
        .into_iter()
        .map(|[v]| usize::try_from(v).unwrap())
        .collect();
    let hints: Vec<_> = if args.get(3).is_some_and(|s| s == "hints") {
        read::<1>(&dir.join("hints.bin"))
            .into_iter()
            .map(|[v]| usize::try_from(v).unwrap())
            .collect()
    } else {
        Vec::new()
    };
    assert_eq!(order.len(), p.len());
    // As in CAD recovery, condition predicate inputs only. Never move a physical node.
    let sites: Vec<_> = order
        .iter()
        .map(|&i| p[i].map(|x| (x * 2f64.powi(40)).round()))
        .collect();
    let start = Instant::now();
    let hull = Triangulation::parallel_with_hints(&sites, threads, 750_000, &hints).unwrap();
    let fill = start.elapsed().as_secs_f64();
    let new: Vec<_> = hull
        .into_cells()
        .into_iter()
        .map(|t| t.map(|i| order[i]))
        .collect();
    let (out, removed) = select(&p, &old, &new);
    let pass = start.elapsed().as_secs_f64();
    assert!(out.len() <= 250_000);
    let bytes: Vec<_> = out
        .iter()
        .flatten()
        .flat_map(|&v| (v as u64).to_le_bytes())
        .collect();
    fs::write(dir.join("out.bin"), bytes).unwrap();
    println!(
        "{}",
        serde_json::json!({"workers":threads,"fill_seconds":fill,"pass_seconds":pass,
        "hull_tets":new.len(),"removed":removed,"added":out.len()+removed-old.len()})
    );
}
