//! Tecplot ASCII finite-element zones (`.dat`, `.tec`), in the legacy point form.
//!
//! The zone header is the `F=FEPOINT` form that readers of the older and of the
//! current format both accept: the nodes one per line, then the elements by
//! one-based node numbers local to the zone.
use crate::{CellType, Error, Mesh, Number, region_name};
use std::collections::BTreeMap;
use std::io::Write;

pub(crate) fn write<W: Write>(mesh: &Mesh, writer: &mut W) -> Result<(), Error> {
    let element = match mesh.cell_type {
        CellType::Triangle => "TRIANGLE",
        CellType::Tet4 => "TETRAHEDRON",
        CellType::Tet10 => {
            return Err(Error::Unsupported(
                "Tecplot point-form zones have no quadratic tetrahedron: \
                 write a linear mesh or use another format"
                    .into(),
            ));
        }
    };
    if mesh.points.is_empty() || mesh.cells.is_empty() {
        return Err(Error::Unsupported(
            "a Tecplot zone needs at least one node and one element".into(),
        ));
    }
    let nodes = mesh.cell_type.nodes();
    writeln!(writer, "TITLE = \"Meshers mesh\"")?;
    writeln!(writer, "VARIABLES = \"X\" \"Y\" \"Z\"")?;
    if mesh.regions.is_empty() {
        // One zone on all the points, so that node numbers are the ones of the mesh.
        writeln!(
            writer,
            "ZONE T=\"mesh\", N={}, E={}, F=FEPOINT, ET={element}",
            mesh.points.len(),
            mesh.cell_count()
        )?;
        for point in &mesh.points {
            node(writer, point)?;
        }
        for cell in mesh.cells.chunks_exact(nodes) {
            cell_line(writer, cell.iter().map(|v| *v as usize + 1))?;
        }
        return Ok(());
    }
    let mut by_region: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (cell_idx, &region) in mesh.regions.iter().take(mesh.cell_count()).enumerate() {
        by_region.entry(region).or_default().push(cell_idx);
    }
    // Generation-stamped membership and local 1-based node indices for the active zone.
    let mut seen = vec![0_usize; mesh.points.len()];
    let mut local = vec![0_usize; mesh.points.len()];
    let mut used_nodes = Vec::new();
    for (zone_idx, (region, cell_indices)) in by_region.into_iter().enumerate() {
        let stamp = zone_idx + 1;
        used_nodes.clear();
        for &cell_idx in &cell_indices {
            let start = cell_idx * nodes;
            for &v in &mesh.cells[start..start + nodes] {
                let idx = v as usize;
                if seen[idx] != stamp {
                    seen[idx] = stamp;
                    used_nodes.push(idx);
                }
            }
        }
        // Nodes keep the order they have in the mesh.
        used_nodes.sort_unstable();
        for (local_idx, &global_idx) in used_nodes.iter().enumerate() {
            local[global_idx] = local_idx + 1;
        }
        writeln!(
            writer,
            "ZONE T=\"region_{}\", N={}, E={}, F=FEPOINT, ET={element}",
            region_name(region),
            used_nodes.len(),
            cell_indices.len(),
        )?;
        for &global_idx in &used_nodes {
            node(writer, &mesh.points[global_idx])?;
        }
        for &cell_idx in &cell_indices {
            let start = cell_idx * nodes;
            cell_line(
                writer,
                mesh.cells[start..start + nodes]
                    .iter()
                    .map(|v| local[*v as usize]),
            )?;
        }
    }
    Ok(())
}

fn node<W: Write>(writer: &mut W, [x, y, z]: &[f64; 3]) -> Result<(), Error> {
    writeln!(writer, "{} {} {}", Number(*x), Number(*y), Number(*z))?;
    Ok(())
}

fn cell_line<W: Write>(writer: &mut W, numbers: impl Iterator<Item = usize>) -> Result<(), Error> {
    for (position, number) in numbers.enumerate() {
        if position != 0 {
            write!(writer, " ")?;
        }
        write!(writer, "{number}")?;
    }
    writeln!(writer)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::fixtures::*;
    use crate::{Error, Format, NO_REGION, write};

    #[test]
    fn regions_are_zones_with_their_own_nodes() {
        let expected = r#"TITLE = "Meshers mesh"
VARIABLES = "X" "Y" "Z"
ZONE T="region_3", N=4, E=1, F=FEPOINT, ET=TETRAHEDRON
0 0 0
1 0 0
0 1 0
0 0 1
1 2 3 4
ZONE T="region_7", N=4, E=1, F=FEPOINT, ET=TETRAHEDRON
0 0 0
1 0 0
0 1 0
0 0 -1
1 3 2 4
"#;
        assert_eq!(text(&two_regions(), Format::Tecplot), expected);
    }

    #[test]
    fn a_mesh_without_regions_is_one_zone() {
        let mut mesh = two_regions();
        mesh.regions.clear();
        mesh.interfaces.clear();
        mesh.interface_regions.clear();
        mesh.points[1] = [1. / 3., 1e-7, -2.5e20];
        let expected = r#"TITLE = "Meshers mesh"
VARIABLES = "X" "Y" "Z"
ZONE T="mesh", N=5, E=2, F=FEPOINT, ET=TETRAHEDRON
0 0 0
0.3333333333333333 1e-7 -2.5e20
0 1 0
0 0 1
0 0 -1
1 2 3 4
1 3 2 5
"#;
        assert_eq!(text(&mesh, Format::Tecplot), expected);
    }

    #[test]
    fn triangles_are_zones_by_tag() {
        let expected = r#"TITLE = "Meshers mesh"
VARIABLES = "X" "Y" "Z"
ZONE T="region_0", N=3, E=1, F=FEPOINT, ET=TRIANGLE
0 0 0
1 0 0
1 1 0
1 2 3
ZONE T="region_5", N=3, E=1, F=FEPOINT, ET=TRIANGLE
0 0 0
1 1 0
0 1 0.5
1 2 3
"#;
        assert_eq!(text(&square(), Format::Tecplot), expected);
    }

    #[test]
    fn coordinates_read_back_exactly() {
        let mut mesh = tetrahedron();
        mesh.points[3] = [0.1 + 0.2, -1. / 3., 6.02214076e23];
        let file = text(&mesh, Format::Tecplot);
        let line = file.lines().nth(6).unwrap();
        let values: Vec<f64> = line
            .split_ascii_whitespace()
            .map(|value| value.parse().unwrap())
            .collect();
        assert_eq!(values, mesh.points[3]);
    }

    #[test]
    fn cells_without_region_have_their_zone() {
        let mut mesh = two_regions();
        mesh.regions[1] = NO_REGION;
        mesh.interface_regions[0] = [3, NO_REGION];
        let file = text(&mesh, Format::Tecplot);
        assert!(file.contains("ZONE T=\"region_3\", N=4, E=1,"));
        assert!(file.contains("ZONE T=\"region_none\", N=4, E=1,"));
    }

    #[test]
    fn quadratic_and_empty_meshes_are_refused() {
        let mut data = Vec::new();
        let error = write(&quadratic(), &mut data, Format::Tecplot).unwrap_err();
        assert!(matches!(&error, Error::Unsupported(_)), "{error}");
        assert!(error.to_string().contains("quadratic"));
        let mut empty = square();
        empty.cells.clear();
        empty.regions.clear();
        assert!(matches!(
            write(&empty, &mut data, Format::Tecplot),
            Err(Error::Unsupported(_))
        ));
        assert!(data.is_empty());
    }

    #[test]
    #[ignore]
    fn bench_tecplot_100_regions_check() {
        let n_pts = 25_000u32;
        let n_cells = 100_000usize;
        let points: Vec<[f64; 3]> = (0..n_pts)
            .map(|i| {
                let x = f64::from(i % 50);
                let y = f64::from((i / 50) % 50);
                let z = f64::from(i / 2500);
                [x, y, z]
            })
            .collect();
        let mut cells = Vec::with_capacity(n_cells * 4);
        let mut regions = Vec::with_capacity(n_cells);
        for c in 0..n_cells {
            let r = c % 100;
            let base = (r as u32) * 250 + ((c / 100) as u32 % 246);
            cells.extend([base, base + 1, base + 2, base + 3]);
            regions.push(if r == 99 { NO_REGION } else { (r as u32) * 3 });
        }
        let mesh = crate::Mesh {
            points,
            cell_type: crate::CellType::Tet4,
            cells,
            regions,
            ..crate::Mesh::default()
        };
        let mut times = Vec::new();
        let mut hash = 0xcbf29ce484222325u64;
        let mut bytes_len = 0usize;
        for run in 0..3 {
            let mut buf = Vec::with_capacity(12 * 1024 * 1024);
            let start = std::time::Instant::now();
            write(&mesh, &mut buf, Format::Tecplot).unwrap();
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            if run == 0 {
                bytes_len = buf.len();
                for &b in &buf {
                    hash ^= u64::from(b);
                    hash = hash.wrapping_mul(0x100000001b3);
                }
            }
        }
        times.sort_by(f64::total_cmp);
        println!(
            "BENCH tecplot_100_regions: pts={} cells={} bytes={} median_ms={:.3} all_ms={:.3?} hash={:016x}",
            n_pts, n_cells, bytes_len, times[1], times, hash
        );
    }
}
