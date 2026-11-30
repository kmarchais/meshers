//! Subdivide an archived visibility-kernel fan without moving its tagged skin.
use meshers_core::{Point, Tet, determinant};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::error::Error;
use std::io;

type Tri = [usize; 3];

#[derive(Deserialize, Serialize)]
struct Mesh {
    points: Vec<Point>,
    tetrahedra: Vec<Tet>,
    surface: Vec<Tri>,
    boundary_tags: Vec<usize>,
}

fn subdivide(mesh: &mut Mesh, levels: usize, radii: &[f64]) -> Result<(), &'static str> {
    if radii.iter().any(|r| !(0. < *r && *r < 1.)) || radii.windows(2).any(|p| p[0] >= p[1]) {
        return Err("inner radii must increase strictly between zero and one");
    }
    for _ in 0..levels {
        // One midpoint per shell edge, including edges between pieces and between CAD tags.
        let mut midpoints = BTreeMap::new();
        let mut split = |[a, b, c]: Tri| {
            let [u, v, w] = [[a, b], [b, c], [c, a]].map(|[i, j]| {
                *midpoints.entry((i.min(j), i.max(j))).or_insert_with(|| {
                    mesh.points.push(std::array::from_fn(|k| {
                        (mesh.points[i][k] + mesh.points[j][k]) / 2.
                    }));
                    mesh.points.len() - 1
                })
            });
            [[a, u, w], [u, b, v], [w, v, c], [u, v, w]]
        };
        mesh.tetrahedra = mesh
            .tetrahedra
            .iter()
            .flat_map(|&[o, a, b, c]| split([a, b, c]).map(|[x, y, z]| [o, x, y, z]))
            .collect();
        mesh.surface = mesh.surface.iter().flat_map(|&tri| split(tri)).collect();
        mesh.boundary_tags = mesh
            .boundary_tags
            .iter()
            .flat_map(|&tag| [tag; 4])
            .collect();
    }
    let mut rays = BTreeMap::new();
    for [o, a, b, c] in std::mem::take(&mut mesh.tetrahedra) {
        let mut outer = [a, b, c];
        outer.sort_unstable(); // Every adjacent prism chooses the same diagonal along a shared ray pair.
        let mut upper = outer;
        let mut emit = |mut tet: Tet, points: &[Point]| -> Result<(), &'static str> {
            let det = determinant(tet.map(|i| points[i]));
            if !det.is_finite() || det == 0. {
                return Err("degenerate radial tetrahedron");
            }
            if det < 0. {
                tet.swap(2, 3);
            }
            mesh.tetrahedra.push(tet);
            Ok(())
        };
        for (layer, &r) in radii.iter().enumerate().rev() {
            let lower = outer.map(|v| {
                *rays.entry((o, v, layer)).or_insert_with(|| {
                    mesh.points.push(std::array::from_fn(|k| {
                        mesh.points[o][k] + r * (mesh.points[v][k] - mesh.points[o][k])
                    }));
                    mesh.points.len() - 1
                })
            });
            let [a, b, c] = lower;
            let [x, y, z] = upper;
            for tet in [[a, b, c, z], [a, b, y, z], [a, x, y, z]] {
                emit(tet, &mesh.points)?;
            }
            upper = lower;
        }
        emit([o, upper[0], upper[1], upper[2]], &mesh.points)?;
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut args = std::env::args().skip(1);
    let levels = args
        .next()
        .ok_or("missing surface refinement level")?
        .parse()?;
    let radii = args.map(|s| s.parse()).collect::<Result<Vec<_>, _>>()?;
    let mut mesh: Mesh = serde_json::from_reader(io::stdin().lock())?;
    subdivide(&mut mesh, levels, &radii)?;
    serde_json::to_writer(io::stdout().lock(), &mesh)?;
    Ok(())
}
