//! Tecplot ASCII finite-element zones (`.dat`, `.tec`), in the legacy point form.
//!
//! The zone header is the `F=FEPOINT` form that readers of the older and of the
//! current format both accept: the nodes one per line, then the elements by
//! one-based node numbers local to the zone.
use crate::{CellType, Error, Mesh, Number, region_name};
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
    let mut regions = mesh.regions.clone();
    regions.sort_unstable();
    regions.dedup();
    // Local number of each node in the zone being written, 0 when it is not used.
    let mut local = vec![0_usize; mesh.points.len()];
    for region in regions {
        local.fill(0);
        let cells = || {
            mesh.cells
                .chunks_exact(nodes)
                .zip(&mesh.regions)
                .filter(move |(_, r)| **r == region)
                .map(|(cell, _)| cell)
        };
        for v in cells().flatten() {
            local[*v as usize] = 1;
        }
        // Nodes keep the order they have in the mesh.
        let mut count = 0;
        for slot in &mut local {
            if *slot != 0 {
                count += 1;
                *slot = count;
            }
        }
        writeln!(
            writer,
            "ZONE T=\"region_{}\", N={count}, E={}, F=FEPOINT, ET={element}",
            region_name(region),
            cells().count()
        )?;
        for (point, slot) in mesh.points.iter().zip(&local) {
            if *slot != 0 {
                node(writer, point)?;
            }
        }
        for cell in cells() {
            cell_line(writer, cell.iter().map(|v| local[*v as usize]))?;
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
}
