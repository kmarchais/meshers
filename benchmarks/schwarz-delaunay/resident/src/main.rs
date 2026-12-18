//! Run one release trial. Verification and publishing the arrays for hashing
//! take place after the timer stops.
mod device;
#[path = "../../../../crates/meshers-core/examples/schwarz_delaunay/regions.rs"]
mod regions;
use meshers_core::{Point, Tet, delaunay::Triangulation, determinant, quality};
use serde_json::{Value, json};
use std::path::Path;
use std::time::Instant;

fn face([a, b, c]: [usize; 3]) -> u64 {
    let mut f = [a as u64, b as u64, c as u64];
    f.sort_unstable();
    let reverse = (a > b) ^ (b > c) ^ (a > c);
    (((f[0] << 42) | (f[1] << 21) | f[2]) << 1) | u64::from(reverse)
}

fn audit(p: &[Point], cells: &[Tet], dir: &Path) -> Value {
    let mut used = vec![false; p.len()];
    let mut faces = Vec::with_capacity(cells.len() * 4);
    let mut q = Vec::with_capacity(cells.len());
    let mut volume = 0.;
    for &[a, b, c, d] in cells {
        let xyz = [a, b, c, d].map(|i| {
            used[i] = true;
            p[i]
        });
        let v = determinant(xyz) / 6.;
        assert!(v > 0.);
        volume += v;
        q.push(quality(xyz).powf(1.5));
        faces.extend([[a, c, b], [a, b, d], [a, d, c], [b, c, d]].map(face));
    }
    assert!(used.iter().all(|&b| b));
    faces.sort_unstable();
    let mut skin = Vec::new();
    for group in faces.chunk_by(|x, y| x >> 1 == y >> 1) {
        match group {
            [f] => skin.push(*f),
            [a, b] if a ^ b == 1 => {}
            _ => panic!("invalid oriented incidence"),
        }
    }
    let mut expected: Vec<_> = regions::read::<3>(&dir.join("skin.bin"))
        .into_iter()
        .map(|r| face(r.map(|i| usize::try_from(i).unwrap())))
        .collect();
    expected.sort_unstable();
    assert!(skin == expected, "boundary mismatch");
    q.sort_unstable_by(f64::total_cmp);
    json!({"tet4":cells.len(),"nodes":p.len(),"boundary":skin.len(),"volume":volume,
        "min":q[0],"p01":q[q.len()/100],"median":q[q.len()/2],"below02":q.partition_point(|&v|v<0.2)})
}

fn indices(path: &Path) -> Vec<usize> {
    regions::read::<1>(path)
        .into_iter()
        .map(|[v]| usize::try_from(v).unwrap())
        .collect()
}

fn write(path: &Path, tets: &[Tet]) {
    let bytes: Vec<_> = tets
        .iter()
        .flatten()
        .flat_map(|&v| (v as u64).to_le_bytes())
        .collect();
    std::fs::write(path, bytes).unwrap();
}

fn main() -> Result<(), String> {
    let args: Vec<_> = std::env::args().collect();
    let dir = Path::new(&args[1]);
    let mode = &args[2];
    let threads: usize = args[3].parse().unwrap();
    let width: usize = args[4].parse().unwrap();
    let p: Vec<Point> = regions::read(&dir.join("points.bin"))
        .into_iter()
        .map(|v| v.map(f64::from_bits))
        .collect();
    assert!(p.len() < (1 << 21) && p.iter().flatten().all(|x| x.abs() < 8.));
    let old: Vec<Tet> = regions::read(&dir.join("tets.bin"))
        .into_iter()
        .map(|v| v.map(|i| usize::try_from(i).unwrap()))
        .collect();
    if mode == "native" {
        println!("{}", audit(&p, &old, dir));
        return Ok(());
    }
    let order = indices(&dir.join("order.bin"));
    let hints = indices(&dir.join("hints.bin"));
    assert_eq!(p.len(), order.len());
    assert_eq!(p.len(), hints.len());
    let sites: Vec<_> = order
        .iter()
        .map(|&i| p[i].map(|x| (x * 2f64.powi(40)).round()))
        .collect();
    let capacity = p.len() * 12;
    let mut gpu = Value::Null;
    let start = Instant::now();
    let hull = match mode.as_str() {
        "cuda" => {
            let mut device = device::Device::new(&sites, width, capacity)?;
            let init = start.elapsed().as_secs_f64();
            let (hull, stats) =
                Triangulation::accelerated(&sites, threads, capacity, &hints, width, &mut device)?;
            assert!(stats.committed > 0);
            gpu = json!({"init":init,"stats":stats,"kernel_ms":device.ms,"rejected":device.rejected,
                "allocated_bytes":sites.len()*24+capacity*36+width*268+65536*36});
            hull
        }
        "cpu" => Triangulation::parallel_with_hints(&sites, threads, capacity, &hints)?,
        _ => return Err("unknown mode".into()),
    };
    let fill = start.elapsed().as_secs_f64();
    let new: Vec<_> = hull
        .into_cells()
        .into_iter()
        .map(|t| t.map(|i| order[i]))
        .collect();
    let (out, removed) = regions::select(&p, &old, &new);
    let seconds = start.elapsed().as_secs_f64();
    assert!(removed > 0);
    let metrics = if args.get(5).is_some_and(|s| s == "audit") {
        audit(&p, &out, dir)
    } else {
        Value::Null
    };
    write(&dir.join("hull.bin"), &new);
    write(&dir.join("out.bin"), &out);
    println!(
        "{}",
        json!({"workers":threads,"fill":fill,"pass":seconds,"gpu":gpu,"hull_tets":new.len(),
        "removed":removed,"added":out.len()+removed-old.len(),"metrics":metrics})
    );
    Ok(())
}
