//! VTK XML unstructured grids (`.vtu`), ASCII data arrays.
use crate::{CellType, Error, Mesh, Number};
use std::io::Write;

const INDENT: &str = "          ";

pub(crate) fn write<W: Write>(
    mesh: &Mesh,
    writer: &mut W,
    pairs: [&[[u32; 2]]; 3],
) -> Result<(), Error> {
    mesh.midpoints()?;
    let nodes = mesh.cell_type.nodes();
    // VTK cell types: triangle, tetrahedron, quadratic tetrahedron. The node
    // order of the quadratic tetrahedron is the one of this crate.
    let vtk_type = match mesh.cell_type {
        CellType::Triangle => 5,
        CellType::Tet4 => 10,
        CellType::Tet10 => 24,
    };
    let cells = mesh.cell_count();
    writeln!(writer, "<?xml version=\"1.0\"?>")?;
    writeln!(
        writer,
        "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">"
    )?;
    writeln!(writer, "  <UnstructuredGrid>")?;
    if !mesh.boundary.is_empty()
        || !mesh.interfaces.is_empty()
        || pairs.iter().any(|p| !p.is_empty())
    {
        writeln!(writer, "    <FieldData>")?;
        if !mesh.boundary.is_empty() {
            writeln!(
                writer,
                r#"      <DataArray type="UInt32" Name="boundary" NumberOfComponents="4" NumberOfTuples="{}" format="ascii">"#,
                mesh.boundary.len()
            )?;
            for ([a, b, c], tag) in mesh.boundary.iter().zip(&mesh.boundary_tags) {
                writeln!(writer, "{INDENT}{a} {b} {c} {tag}")?;
            }
            writeln!(writer, "      </DataArray>")?;
        }
        if !mesh.interfaces.is_empty() {
            writeln!(
                writer,
                r#"      <DataArray type="UInt32" Name="interfaces" NumberOfComponents="5" NumberOfTuples="{}" format="ascii">"#,
                mesh.interfaces.len()
            )?;
            for ([a, b, c], [lo, hi]) in mesh.interfaces.iter().zip(&mesh.interface_regions) {
                writeln!(writer, "{INDENT}{a} {b} {c} {lo} {hi}")?;
            }
            writeln!(writer, "      </DataArray>")?;
        }
        for (axis, nodes) in ["x", "y", "z"].into_iter().zip(pairs) {
            if nodes.is_empty() {
                continue;
            }
            writeln!(
                writer,
                r#"      <DataArray type="UInt32" Name="periodic_{axis}" NumberOfComponents="2" NumberOfTuples="{}" format="ascii">"#,
                nodes.len()
            )?;
            for &[source, target] in nodes {
                if source.max(target) as usize >= mesh.points.len() {
                    return Err(Error::InvalidMesh(
                        "periodic node index out of range".into(),
                    ));
                }
                writeln!(writer, "{INDENT}{source} {target}")?;
            }
            writeln!(writer, "      </DataArray>")?;
        }
        writeln!(writer, "    </FieldData>")?;
    }
    writeln!(
        writer,
        "    <Piece NumberOfPoints=\"{}\" NumberOfCells=\"{cells}\">",
        mesh.points.len()
    )?;
    writeln!(writer, "      <Points>")?;
    writeln!(
        writer,
        "        <DataArray type=\"Float64\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for [x, y, z] in &mesh.points {
        writeln!(
            writer,
            "{INDENT}{} {} {}",
            Number(*x),
            Number(*y),
            Number(*z)
        )?;
    }
    writeln!(writer, "        </DataArray>")?;
    writeln!(writer, "      </Points>")?;
    writeln!(writer, "      <Cells>")?;
    writeln!(
        writer,
        "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">"
    )?;
    for cell in mesh.cells.chunks_exact(nodes) {
        write!(writer, "{INDENT}{}", cell[0])?;
        for v in &cell[1..] {
            write!(writer, " {v}")?;
        }
        writeln!(writer)?;
    }
    writeln!(writer, "        </DataArray>")?;
    writeln!(
        writer,
        "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">"
    )?;
    for cell in 1..=cells {
        writeln!(writer, "{INDENT}{}", cell * nodes)?;
    }
    writeln!(writer, "        </DataArray>")?;
    writeln!(
        writer,
        "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">"
    )?;
    for _ in 0..cells {
        writeln!(writer, "{INDENT}{vtk_type}")?;
    }
    writeln!(writer, "        </DataArray>")?;
    writeln!(writer, "      </Cells>")?;
    if !mesh.regions.is_empty() {
        writeln!(writer, "      <CellData Scalars=\"region\">")?;
        writeln!(
            writer,
            "        <DataArray type=\"UInt32\" Name=\"region\" format=\"ascii\">"
        )?;
        for region in &mesh.regions {
            writeln!(writer, "{INDENT}{region}")?;
        }
        writeln!(writer, "        </DataArray>")?;
        writeln!(writer, "      </CellData>")?;
    }
    writeln!(writer, "    </Piece>")?;
    writeln!(writer, "  </UnstructuredGrid>")?;
    writeln!(writer, "</VTKFile>")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::Format;
    use crate::fixtures::*;

    /// Element names in document order, checking that every tag closes the last
    /// open one and that attribute quotes are paired.
    fn elements(xml: &str) -> Vec<String> {
        let mut open: Vec<String> = Vec::new();
        let mut names = Vec::new();
        let mut rest = xml;
        while let Some(start) = rest.find('<') {
            assert!(!rest[..start].contains('>'), "stray `>`");
            let end = start + rest[start..].find('>').expect("unterminated tag");
            let tag = &rest[start + 1..end];
            rest = &rest[end + 1..];
            if tag.starts_with('?') {
                assert!(tag.ends_with('?'));
                continue;
            }
            assert!(tag.matches('"').count().is_multiple_of(2), "{tag}");
            if let Some(name) = tag.strip_prefix('/') {
                assert_eq!(open.pop().as_deref(), Some(name));
            } else {
                let name = tag.split_ascii_whitespace().next().unwrap().to_string();
                names.push(name.clone());
                if !tag.ends_with('/') {
                    open.push(name);
                }
            }
        }
        assert!(open.is_empty(), "unclosed {open:?}");
        assert!(!rest.contains('>'));
        names
    }

    #[test]
    fn text_is_the_expected_one() {
        let expected = r#"<?xml version="1.0"?>
<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">
  <UnstructuredGrid>
    <FieldData>
      <DataArray type="UInt32" Name="boundary" NumberOfComponents="4" NumberOfTuples="4" format="ascii">
          1 2 3 0
          0 2 1 5
          0 1 3 3
          0 3 2 1
      </DataArray>
    </FieldData>
    <Piece NumberOfPoints="4" NumberOfCells="1">
      <Points>
        <DataArray type="Float64" Name="Points" NumberOfComponents="3" format="ascii">
          0 0 0
          1 0 0
          0 1 0
          0 0 0.5
        </DataArray>
      </Points>
      <Cells>
        <DataArray type="Int64" Name="connectivity" format="ascii">
          0 1 2 3
        </DataArray>
        <DataArray type="Int64" Name="offsets" format="ascii">
          4
        </DataArray>
        <DataArray type="UInt8" Name="types" format="ascii">
          10
        </DataArray>
      </Cells>
      <CellData Scalars="region">
        <DataArray type="UInt32" Name="region" format="ascii">
          0
        </DataArray>
      </CellData>
    </Piece>
  </UnstructuredGrid>
</VTKFile>
"#;
        assert_eq!(text(&tetrahedron(), Format::Vtu), expected);
    }

    #[test]
    fn every_cell_type_gives_well_formed_xml() {
        for (mesh, vtk_type, arrays) in [
            (square(), "5", 5),
            (two_regions(), "10", 7),
            (quadratic(), "24", 6),
        ] {
            let xml = text(&mesh, Format::Vtu);
            let names = elements(&xml);
            assert_eq!(names[0], "VTKFile");
            assert_eq!(
                names.iter().filter(|name| *name == "DataArray").count(),
                arrays
            );
            let cells = mesh.cell_count();
            assert!(xml.contains(&format!("NumberOfCells=\"{cells}\"")));
            let types = xml
                .split("Name=\"types\" format=\"ascii\">")
                .nth(1)
                .unwrap()
                .split('<')
                .next()
                .unwrap();
            let types: Vec<&str> = types.split_ascii_whitespace().collect();
            assert_eq!(types, vec![vtk_type; cells]);
        }
        // Without regions there is no cell data.
        let mut plain = tetrahedron();
        plain.regions.clear();
        let xml = text(&plain, Format::Vtu);
        assert!(!xml.contains("CellData"));
        assert_eq!(elements(&xml).len(), 11);
        assert!(text(&two_regions(), Format::Vtu).contains("0 2 1 3 7"));
    }

    #[test]
    fn inconsistent_midpoints_are_rejected_before_writing() {
        let mut mesh = quadratic();
        mesh.cells.extend(0..10);
        mesh.cells.swap(14, 15);
        mesh.regions.push(1);
        for format in [Format::Vtu, Format::Abaqus] {
            let mut data = Vec::new();
            assert!(crate::write(&mesh, &mut data, format).is_err());
            assert!(data.is_empty());
        }
    }

    #[test]
    fn quadratic_cells_keep_their_ten_nodes() {
        let xml = text(&quadratic(), Format::Vtu);
        assert!(xml.contains("\n          0 1 2 3 4 5 6 7 8 9\n"));
        assert!(
            xml.contains("\n          10\n        </DataArray>\n        <DataArray type=\"UInt8\"")
        );
        assert!(xml.contains(&format!("\n          {}\n", u32::MAX)));
    }
}
