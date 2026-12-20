//! Abaqus input files (`.inp`): nodes, elements, sets and element-based surfaces.
use crate::{CellType, Error, Mesh, Number, boundary_name, region_name};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;

/// Largest number of entries on a data line of a set.
const PER_LINE: usize = 16;

/// Face identifier `S<k>` of a tetrahedron, by the local corner the face leaves
/// out: `S1` is the face of corners 1-2-3 of the element (one-based), `S2` of
/// 1-4-2, `S3` of 2-4-3 and `S4` of 3-4-1.
const FACE_WITHOUT: [u8; 4] = [3, 4, 2, 1];

/// One-based numbers, `PER_LINE` on each line.
fn list<W: Write>(writer: &mut W, items: impl IntoIterator<Item = usize>) -> Result<(), Error> {
    let mut column = 0;
    for item in items {
        if column == PER_LINE {
            writeln!(writer)?;
            column = 0;
        }
        if column > 0 {
            write!(writer, ", ")?;
        }
        write!(writer, "{item}")?;
        column += 1;
    }
    if column > 0 {
        writeln!(writer)?;
    }
    Ok(())
}

fn key(mut triangle: [u32; 3]) -> [u32; 3] {
    triangle.sort_unstable();
    triangle
}

/// For each boundary and interface triangle, by sorted corners, the cells it is
/// a face of: cell index and local corner left out.
fn owners(mesh: &Mesh) -> HashMap<[u32; 3], Vec<(usize, usize)>> {
    let mut faces: HashMap<[u32; 3], Vec<(usize, usize)>> = mesh
        .boundary
        .iter()
        .chain(&mesh.interfaces)
        .map(|triangle| (key(*triangle), Vec::new()))
        .collect();
    let cells = mesh.cells.chunks_exact(mesh.cell_type.nodes());
    for (cell, nodes) in cells.enumerate() {
        for without in 0..4 {
            let face = [
                nodes[(without + 1) % 4],
                nodes[(without + 2) % 4],
                nodes[(without + 3) % 4],
            ];
            if let Some(found) = faces.get_mut(&key(face)) {
                found.push((cell, without));
            }
        }
    }
    faces
}

/// One-based nodes of a triangle, with its mid-edge nodes in a quadratic mesh.
fn add_nodes(
    mesh: &Mesh,
    middle: &HashMap<[u32; 2], u32>,
    triangle: [u32; 3],
    set: &mut BTreeSet<usize>,
) -> Result<(), Error> {
    if mesh.cell_type == CellType::Tet10 {
        set.extend(Mesh::quadratic_triangle(triangle, middle)?.map(|node| node as usize + 1));
    } else {
        set.extend(triangle.map(|node| node as usize + 1));
    }
    Ok(())
}

fn surface<W: Write>(writer: &mut W, name: &str, sides: &[(usize, usize)]) -> Result<(), Error> {
    writeln!(writer, "*SURFACE, TYPE=ELEMENT, NAME={name}")?;
    for (cell, without) in sides {
        writeln!(writer, "{}, S{}", cell + 1, FACE_WITHOUT[*without])?;
    }
    Ok(())
}

pub(crate) fn write<W: Write>(mesh: &Mesh, writer: &mut W) -> Result<(), Error> {
    let middle = mesh.midpoints()?;
    let kind = match mesh.cell_type {
        CellType::Triangle => {
            return Err(Error::Unsupported(
                "an Abaqus input file is written from a tetrahedral mesh".into(),
            ));
        }
        CellType::Tet4 => "C3D4",
        CellType::Tet10 => "C3D10",
    };
    writeln!(writer, "*HEADING")?;
    writeln!(writer, "Meshers mesh")?;
    writeln!(writer, "*NODE")?;
    for (index, [x, y, z]) in mesh.points.iter().enumerate() {
        writeln!(
            writer,
            "{}, {}, {}, {}",
            index + 1,
            Number(*x),
            Number(*y),
            Number(*z)
        )?;
    }
    writeln!(writer, "*ELEMENT, TYPE={kind}, ELSET=ALL")?;
    for (index, cell) in mesh.cells.chunks_exact(mesh.cell_type.nodes()).enumerate() {
        write!(writer, "{}", index + 1)?;
        for node in cell {
            write!(writer, ", {}", node + 1)?;
        }
        writeln!(writer)?;
    }

    let mut regions: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (cell, region) in mesh.regions.iter().enumerate() {
        regions.entry(*region).or_default().push(cell + 1);
    }
    for (region, cells) in &regions {
        let name = region_name(*region).to_ascii_uppercase();
        writeln!(writer, "*ELSET, ELSET=REGION_{name}")?;
        list(writer, cells.iter().copied())?;
    }

    // Consume each face once, including across different tags and orientations.
    let mut faces = owners(mesh);
    let mut tags: BTreeMap<u32, Vec<[u32; 3]>> = BTreeMap::new();
    for (triangle, tag) in mesh.boundary.iter().zip(&mesh.boundary_tags) {
        tags.entry(*tag).or_default().push(*triangle);
    }
    for (tag, triangles) in &tags {
        let name = boundary_name(*tag).to_ascii_uppercase();
        let mut nodes = BTreeSet::new();
        let mut sides = Vec::with_capacity(triangles.len());
        for triangle in triangles {
            add_nodes(mesh, &middle, *triangle, &mut nodes)?;
            let owners = faces.remove(&key(*triangle)).unwrap_or_default();
            let [side] = owners.as_slice() else {
                return Err(Error::InvalidMesh(
                    "a boundary triangle must occur once and have one owner".into(),
                ));
            };
            sides.push(*side);
        }
        writeln!(writer, "*NSET, NSET=BOUNDARY_{name}")?;
        list(writer, nodes)?;
        surface(writer, &format!("SURFACE_{name}"), &sides)?;
    }

    let mut pairs: BTreeMap<[u32; 2], Vec<[u32; 3]>> = BTreeMap::new();
    for (triangle, pair) in mesh.interfaces.iter().zip(&mesh.interface_regions) {
        pairs.entry(*pair).or_default().push(*triangle);
    }
    for (pair, triangles) in &pairs {
        let [first, second] = pair.map(|region| region_name(region).to_ascii_uppercase());
        let mut nodes = BTreeSet::new();
        // The faces seen from the cells of the first region, then of the second.
        let mut sides = [Vec::new(), Vec::new()];
        for triangle in triangles {
            add_nodes(mesh, &middle, *triangle, &mut nodes)?;
            let found = faces.remove(&key(*triangle)).unwrap_or_default();
            if found.len() != 2 || pair[0] >= pair[1] {
                return Err(Error::InvalidMesh(
                    "an interface must occur once with two owners and increasing region IDs".into(),
                ));
            }
            for (side, region) in sides.iter_mut().zip(pair) {
                // An interface needs regions, so there is one per cell.
                let owner = found
                    .iter()
                    .find(|(cell, _)| mesh.regions[*cell] == *region)
                    .ok_or_else(|| {
                        Error::InvalidMesh(
                            "an interface triangle is not a face of a cell of each of its regions"
                                .into(),
                        )
                    })?;
                side.push(*owner);
            }
        }
        writeln!(writer, "*NSET, NSET=INTERFACE_{first}_{second}")?;
        list(writer, nodes)?;
        surface(writer, &format!("INTERFACE_{first}_{second}"), &sides[0])?;
        surface(writer, &format!("INTERFACE_{second}_{first}"), &sides[1])?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::list;
    use crate::fixtures::*;
    use crate::{Error, Format, write};

    /// The data lines that follow a keyword line, up to the next keyword.
    fn block<'a>(text: &'a str, keyword: &str) -> Vec<&'a str> {
        let mut lines = text.lines().skip_while(|line| *line != keyword);
        assert_eq!(
            lines.next(),
            Some(keyword),
            "missing `{keyword}` in\n{text}"
        );
        lines.take_while(|line| !line.starts_with('*')).collect()
    }

    #[test]
    fn text_is_the_expected_one() {
        let expected = "*HEADING\n\
            Meshers mesh\n\
            *NODE\n\
            1, 0, 0, 0\n\
            2, 1, 0, 0\n\
            3, 0, 1, 0\n\
            4, 0, 0, 0.5\n\
            *ELEMENT, TYPE=C3D4, ELSET=ALL\n\
            1, 1, 2, 3, 4\n\
            *ELSET, ELSET=REGION_0\n\
            1\n\
            *NSET, NSET=BOUNDARY_WALL\n\
            2, 3, 4\n\
            *SURFACE, TYPE=ELEMENT, NAME=SURFACE_WALL\n\
            1, S3\n\
            *NSET, NSET=BOUNDARY_XMIN\n\
            1, 3, 4\n\
            *SURFACE, TYPE=ELEMENT, NAME=SURFACE_XMIN\n\
            1, S4\n\
            *NSET, NSET=BOUNDARY_YMIN\n\
            1, 2, 4\n\
            *SURFACE, TYPE=ELEMENT, NAME=SURFACE_YMIN\n\
            1, S2\n\
            *NSET, NSET=BOUNDARY_ZMIN\n\
            1, 2, 3\n\
            *SURFACE, TYPE=ELEMENT, NAME=SURFACE_ZMIN\n\
            1, S1\n";
        assert_eq!(text(&tetrahedron(), Format::Abaqus), expected);
    }

    #[test]
    fn regions_and_interfaces_become_sets_and_surfaces() {
        let inp = text(&two_regions(), Format::Abaqus);
        assert_eq!(
            block(&inp, "*ELEMENT, TYPE=C3D4, ELSET=ALL"),
            ["1, 1, 2, 3, 4", "2, 1, 3, 2, 5"]
        );
        assert_eq!(block(&inp, "*ELSET, ELSET=REGION_3"), ["1"]);
        assert_eq!(block(&inp, "*ELSET, ELSET=REGION_7"), ["2"]);
        assert_eq!(block(&inp, "*NSET, NSET=BOUNDARY_WALL"), ["1, 2, 3, 4, 5"]);
        assert_eq!(
            block(&inp, "*SURFACE, TYPE=ELEMENT, NAME=SURFACE_WALL"),
            ["1, S3", "1, S2", "1, S4", "2, S3", "2, S2", "2, S4"]
        );
        // The shared face is the first face of both elements.
        assert_eq!(block(&inp, "*NSET, NSET=INTERFACE_3_7"), ["1, 2, 3"]);
        assert_eq!(
            block(&inp, "*SURFACE, TYPE=ELEMENT, NAME=INTERFACE_3_7"),
            ["1, S1"]
        );
        assert_eq!(
            block(&inp, "*SURFACE, TYPE=ELEMENT, NAME=INTERFACE_7_3"),
            ["2, S1"]
        );
    }

    #[test]
    fn quadratic_cells_are_c3d10_with_mid_edge_nodes_in_the_sets() {
        let inp = text(&quadratic(), Format::Abaqus);
        assert_eq!(
            block(&inp, "*ELEMENT, TYPE=C3D10, ELSET=ALL"),
            ["1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10"]
        );
        assert_eq!(block(&inp, "*ELSET, ELSET=REGION_NONE"), ["1"]);
        assert_eq!(
            block(&inp, "*NSET, NSET=BOUNDARY_WALL"),
            ["2, 3, 4, 6, 9, 10"]
        );
        assert_eq!(
            block(&inp, "*NSET, NSET=BOUNDARY_ZMIN"),
            ["1, 2, 3, 5, 6, 7"]
        );
        assert_eq!(
            block(&inp, "*SURFACE, TYPE=ELEMENT, NAME=SURFACE_ZMIN"),
            ["1, S1"]
        );
    }

    #[test]
    fn long_sets_wrap_at_sixteen_entries() {
        let mut data = Vec::new();
        list(&mut data, 1..=33).unwrap();
        let text = String::from_utf8(data).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 3);
        assert_eq!(
            lines[0],
            "1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16"
        );
        assert_eq!(lines[2], "33");
        assert!(text.ends_with("33\n"));
        let mut empty = Vec::new();
        list(&mut empty, 0..0).unwrap();
        assert!(empty.is_empty());
    }

    #[test]
    fn ambiguous_load_surfaces_are_refused() {
        let mut internal = two_regions();
        internal.boundary[0] = internal.interfaces[0];
        internal.interfaces.clear();
        internal.interface_regions.clear();
        let mut repeated = tetrahedron();
        repeated.boundary.push([3, 2, 1]);
        repeated.boundary_tags.push(5);
        let mut same_region = two_regions();
        same_region.interface_regions[0] = [3, 3];
        let mut three_owners = two_regions();
        three_owners.cells.extend([0, 1, 2, 5]);
        three_owners.points.push([0., 0., 2.]);
        three_owners.regions.push(9);
        for mesh in [internal, repeated, same_region, three_owners] {
            assert!(matches!(
                write(&mesh, &mut Vec::new(), Format::Abaqus),
                Err(Error::InvalidMesh(_))
            ));
        }
    }

    #[test]
    fn unsupported_and_inconsistent_meshes_are_refused() {
        assert!(matches!(
            write(&square(), &mut Vec::new(), Format::Abaqus),
            Err(Error::Unsupported(_))
        ));
        // A boundary triangle that is not a face of the cell.
        let mut bad = two_regions();
        bad.boundary[0] = [1, 3, 4];
        assert!(matches!(
            write(&bad, &mut Vec::new(), Format::Abaqus),
            Err(Error::InvalidMesh(_))
        ));
        // An interface between regions that do not own the face.
        let mut bad = two_regions();
        bad.interface_regions[0] = [3, 9];
        assert!(matches!(
            write(&bad, &mut Vec::new(), Format::Abaqus),
            Err(Error::InvalidMesh(_))
        ));
    }
}
