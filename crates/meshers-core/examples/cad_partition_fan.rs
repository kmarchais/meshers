//! Research driver for tools/cad_partition.py. Fill closed triangulated cells around
//! interior anchors and reject a shell that is open, folded, or covers its anchor twice.
use meshers_core::{Point, Tet, cross, determinant, dot, norm, sub};
use serde::Deserialize;
use std::collections::BTreeMap;
use std::error::Error;
use std::f64::consts::PI;
use std::io;

#[derive(Deserialize)]
struct Cell {
    anchor: Point,
    shell: Vec<[usize; 3]>,
}

#[derive(Deserialize)]
struct Partition {
    points: Vec<Point>,
    cells: Vec<Cell>,
}

fn tetrahedralize(partition: &Partition) -> Result<Vec<Tet>, String> {
    if partition.cells.is_empty() {
        return Err("empty CAD partition".into());
    }
    let mut tets = Vec::new();
    for (i, cell) in partition.cells.iter().enumerate() {
        let mut edges = BTreeMap::<[usize; 2], (usize, i32)>::new();
        let mut angle = 0.;
        let anchor_id = partition.points.len() + i;
        for &[a, b, c] in &cell.shell {
            if [a, b, c].iter().any(|&v| v >= partition.points.len()) {
                return Err("invalid shell vertex index".into());
            }
            let [p, q, r] = [a, b, c].map(|v| partition.points[v]);
            let det = determinant([cell.anchor, p, q, r]);
            if !det.is_finite() || det <= 0. {
                return Err(format!("piece {} has a nonpositive fan tetrahedron", i + 1));
            }
            let [u, v, w] = [p, q, r].map(|p| {
                let ray = sub(p, cell.anchor);
                let length = norm(ray);
                ray.map(|x| x / length)
            });
            angle += 2. * dot(u, cross(v, w)).atan2(1. + dot(u, v) + dot(v, w) + dot(w, u));
            for [from, to] in [[a, b], [b, c], [c, a]] {
                let (count, balance) = edges.entry([from.min(to), from.max(to)]).or_default();
                *count += 1;
                *balance += if from < to { 1 } else { -1 };
            }
            tets.push([anchor_id, a, b, c]);
        }
        let winding = angle / (4. * PI);
        if edges.values().any(|&pair| pair != (2, 0))
            || !winding.is_finite()
            || (winding - 1.).abs() > 1e-8
        {
            return Err(format!(
                "piece {} has invalid shell incidence or winding {winding}",
                i + 1
            ));
        }
    }
    Ok(tets)
}

fn main() -> Result<(), Box<dyn Error>> {
    let partition: Partition = serde_json::from_reader(io::stdin().lock())?;
    let tets = tetrahedralize(&partition)?;
    serde_json::to_writer(io::stdout().lock(), &tets)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_open_shells_and_invisible_facets() {
        let mut partition = Partition {
            points: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            cells: vec![Cell {
                anchor: [0.25; 3],
                shell: vec![[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]],
            }],
        };
        assert_eq!(tetrahedralize(&partition).unwrap().len(), 4);
        partition.cells[0].anchor = [1.; 3];
        assert!(tetrahedralize(&partition).is_err());
        partition.cells[0].anchor = [0.25; 3];
        partition.cells[0].shell.pop();
        assert!(tetrahedralize(&partition).is_err());
    }
}
