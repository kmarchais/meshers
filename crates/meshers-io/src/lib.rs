//! Write triangle and tetrahedral meshes in standard file formats.
//!
//! | Format | Extension | Write |
//! |---|---|---|
//! | VTK XML unstructured grid | `.vtu` | ASCII, any cell type |
//! | Abaqus input | `.inp` | tetrahedra with element, node and surface sets |
//! | Tecplot ASCII | `.dat`, `.tec` | triangles or linear tetrahedra, one zone per region |
//!
//! Regions become the cell array `region` (VTK), element sets (Abaqus) or zones
//! (Tecplot). Boundary tags and interfaces become node sets and surfaces (Abaqus).
//! The documentation of each [`Format`] variant gives the exact mapping.
//!
//! ```
//! use meshers_io::{CellType, Format, Mesh, write};
//!
//! let mesh = Mesh {
//!     points: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]],
//!     cell_type: CellType::Triangle,
//!     cells: vec![0, 1, 2],
//!     ..Mesh::default()
//! };
//! let mut file = Vec::new();
//! write(&mesh, &mut file, Format::Vtu)?;
//! assert!(String::from_utf8(file).unwrap().contains("NumberOfCells=\"1\""));
//! # Ok::<(), meshers_io::Error>(())
//! ```
mod abaqus;
mod tecplot;
mod vtu;

use std::collections::HashMap;
use std::fmt;
use std::io::Write;
use std::path::Path;

/// Region of a cell that belongs to no region.
pub const NO_REGION: u32 = u32::MAX;

/// Failure to write a mesh file.
#[derive(Debug)]
pub enum Error {
    Io(std::io::Error),
    /// The format cannot hold this mesh.
    Unsupported(String),
    /// The mesh arrays are inconsistent.
    InvalidMesh(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(error) => write!(f, "{error}"),
            Self::Unsupported(message) | Self::InvalidMesh(message) => f.write_str(message),
        }
    }
}

impl std::error::Error for Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(error) => Some(error),
            _ => None,
        }
    }
}

impl From<std::io::Error> for Error {
    fn from(error: std::io::Error) -> Self {
        Self::Io(error)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CellType {
    #[default]
    Triangle,
    /// Linear tetrahedron with a positive volume for corners `0, 1, 2, 3`.
    Tet4,
    /// Quadratic tetrahedron in VTK and Abaqus C3D10 node order: 4 corners, then
    /// the mid-edge nodes of edges (0,1) (1,2) (0,2) (0,3) (1,3) (2,3).
    Tet10,
}

impl CellType {
    pub fn nodes(self) -> usize {
        match self {
            Self::Triangle => 3,
            Self::Tet4 => 4,
            Self::Tet10 => 10,
        }
    }
}

/// Mid-edge nodes of a [`CellType::Tet10`] cell: local corners of each edge, for
/// local nodes 4 to 9.
pub(crate) const TET10_EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];

/// A mesh with the data the file formats can carry. Indices are zero-based.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Mesh {
    pub points: Vec<[f64; 3]>,
    pub cell_type: CellType,
    /// `cell_type.nodes()` indices per cell, one cell after the other.
    pub cells: Vec<u32>,
    /// One id per cell, or empty. For a triangle mesh this is the tag of each
    /// triangle; for a volume mesh, the region of each cell ([`NO_REGION`] for none).
    pub regions: Vec<u32>,
    /// Boundary triangles of a volume mesh, by their corner nodes, outward oriented.
    pub boundary: Vec<[u32; 3]>,
    /// One tag per boundary triangle: 0 for the wall of the solid, 1 to 6 for the
    /// faces x-, x+, y-, y+, z-, z+ of the box.
    pub boundary_tags: Vec<u32>,
    /// Faces between cells of different regions of a volume mesh, by corner nodes.
    pub interfaces: Vec<[u32; 3]>,
    /// The two regions of each interface face, lower id first.
    pub interface_regions: Vec<[u32; 2]>,
}

impl Mesh {
    pub fn cell_count(&self) -> usize {
        self.cells.len() / self.cell_type.nodes()
    }

    /// Check array lengths, index ranges and finite coordinates.
    pub fn validate(&self) -> Result<(), Error> {
        let invalid = |message: &str| Err(Error::InvalidMesh(message.into()));
        if self.points.iter().flatten().any(|v| !v.is_finite()) {
            return invalid("point coordinates must be finite");
        }
        if u32::try_from(self.points.len()).is_err() {
            return invalid("too many points for 32-bit indices");
        }
        if !self.cells.len().is_multiple_of(self.cell_type.nodes()) {
            return invalid("the cell array does not hold whole cells");
        }
        let count = self.points.len();
        let in_range = |v: &u32| (*v as usize) < count;
        if !self.cells.iter().all(in_range)
            || !self.boundary.iter().flatten().all(in_range)
            || !self.interfaces.iter().flatten().all(in_range)
        {
            return invalid("node index out of range");
        }
        if !self.regions.is_empty() && self.regions.len() != self.cell_count() {
            return invalid("one region per cell is required");
        }
        if self.boundary_tags.len() != self.boundary.len() {
            return invalid("one tag per boundary triangle is required");
        }
        if self.interface_regions.len() != self.interfaces.len() {
            return invalid("two regions per interface face are required");
        }
        if self.cell_type == CellType::Triangle
            && (!self.boundary.is_empty() || !self.interfaces.is_empty())
        {
            return invalid("a triangle mesh has no boundary or interface faces");
        }
        if !self.interfaces.is_empty() && self.regions.is_empty() {
            return invalid("interface faces need cell regions");
        }
        Ok(())
    }

    /// Mid-edge node of each cell edge of a quadratic mesh, by sorted corner pair.
    pub(crate) fn midpoints(&self) -> Result<HashMap<[u32; 2], u32>, Error> {
        let mut middle = HashMap::new();
        if self.cell_type == CellType::Tet10 {
            for cell in self.cells.as_chunks::<10>().0 {
                for (edge, [a, b]) in TET10_EDGES.iter().enumerate() {
                    let (a, b) = (cell[*a], cell[*b]);
                    let node = cell[4 + edge];
                    if middle
                        .insert([a.min(b), a.max(b)], node)
                        .is_some_and(|old| old != node)
                    {
                        return Err(Error::InvalidMesh(
                            "conflicting mid-edge nodes on a shared Tet10 edge".into(),
                        ));
                    }
                }
            }
        }
        Ok(middle)
    }

    /// The six nodes of a corner triangle of a quadratic mesh: its corners, then
    /// the mid-edge nodes of edges (0,1) (1,2) (2,0).
    pub(crate) fn quadratic_triangle(
        triangle: [u32; 3],
        middle: &HashMap<[u32; 2], u32>,
    ) -> Result<[u32; 6], Error> {
        let mut nodes = [0; 6];
        for i in 0..3 {
            let (a, b) = (triangle[i], triangle[(i + 1) % 3]);
            nodes[i] = a;
            nodes[3 + i] = *middle.get(&[a.min(b), a.max(b)]).ok_or_else(|| {
                Error::InvalidMesh(
                    "a boundary or interface triangle is not a face of a cell".into(),
                )
            })?;
        }
        Ok(nodes)
    }
}

/// Name of a boundary tag in formats with named groups.
pub(crate) fn boundary_name(tag: u32) -> String {
    match tag {
        0 => "wall".into(),
        1 => "xmin".into(),
        2 => "xmax".into(),
        3 => "ymin".into(),
        4 => "ymax".into(),
        5 => "zmin".into(),
        6 => "zmax".into(),
        _ => format!("boundary_{tag}"),
    }
}

/// Name of a region id in formats with named groups.
pub(crate) fn region_name(region: u32) -> String {
    if region == NO_REGION {
        "none".into()
    } else {
        region.to_string()
    }
}

/// A coordinate in the shortest text that reads back to the same value.
pub(crate) struct Number(pub f64);

impl fmt::Display for Number {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let magnitude = self.0.abs();
        if magnitude == 0. || (1e-5..1e16).contains(&magnitude) {
            write!(f, "{}", self.0)
        } else {
            write!(f, "{:e}", self.0)
        }
    }
}

/// File formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    /// VTK XML unstructured grid in ASCII: the cells, with the regions as the cell
    /// array `region`. Field data stores corner indices followed by
    /// the boundary tag or the two interface regions, in input order.
    Vtu,
    /// Abaqus input file with `C3D4` or `C3D10` elements in `ELSET=ALL`, one
    /// `*ELSET` `REGION_<r>` per region, and per boundary tag a node set
    /// `BOUNDARY_<NAME>` and an element-based surface `SURFACE_<NAME>`. Each pair of
    /// regions with an interface gets the node set `INTERFACE_<a>_<b>` and the two
    /// surfaces `INTERFACE_<a>_<b>` (faces of the cells of region `a`) and
    /// `INTERFACE_<b>_<a>`. Nodes and elements are numbered from 1 in mesh order.
    Abaqus,
    /// Tecplot ASCII with finite-element zones in the legacy point form
    /// (`F=FEPOINT`), which old and new readers accept: triangles or linear
    /// tetrahedra, with the variables `X`, `Y`, `Z`. A mesh with regions gives one
    /// zone per region, named `region_<id>` and sorted by id, each on its own
    /// nodes in mesh order, so that a node shared by two regions is written in
    /// both zones. A mesh without regions is the single zone `mesh` on all the
    /// points. Boundary triangles and interfaces are not written, and quadratic
    /// tetrahedra are refused.
    Tecplot,
}

impl Format {
    /// Format of a file name, from its extension.
    pub fn from_path(path: &Path) -> Option<Self> {
        let extension = path.extension()?.to_str()?.to_ascii_lowercase();
        Some(match extension.as_str() {
            "vtu" => Self::Vtu,
            "inp" => Self::Abaqus,
            "dat" | "tec" => Self::Tecplot,
            _ => return None,
        })
    }
}

fn format_of(path: &Path, format: Option<Format>) -> Result<Format, Error> {
    format.or_else(|| Format::from_path(path)).ok_or_else(|| {
        Error::Unsupported(format!(
            "no mesh format is known for the extension of {}",
            path.display()
        ))
    })
}

/// Write a mesh in the given format.
pub fn write<W: Write>(mesh: &Mesh, writer: &mut W, format: Format) -> Result<(), Error> {
    mesh.validate()?;
    match format {
        Format::Vtu => vtu::write(mesh, writer, [&[]; 3]),
        Format::Abaqus => abaqus::write(mesh, writer),
        Format::Tecplot => tecplot::write(mesh, writer),
    }
}

/// Write a mesh to a file; `None` takes the format from the extension.
///
/// The file is written only once the whole mesh is formatted, so a refused mesh
/// leaves an existing file unchanged.
pub fn write_file(
    mesh: &Mesh,
    path: impl AsRef<Path>,
    format: Option<Format>,
) -> Result<(), Error> {
    write_file_with_pairs(mesh, path, format, [&[]; 3])
}

/// Like [`write_file`], including zero-based periodic node pairs in VTU field
/// data as two-column arrays `periodic_x`, `periodic_y` and `periodic_z`.
/// Empty axes are omitted. Other formats retain their usual output.
pub fn write_file_with_pairs(
    mesh: &Mesh,
    path: impl AsRef<Path>,
    format: Option<Format>,
    pairs: [&[[u32; 2]]; 3],
) -> Result<(), Error> {
    let path = path.as_ref();
    let format = format_of(path, format)?;
    let mut data = Vec::new();
    if format == Format::Vtu {
        mesh.validate()?;
        vtu::write(mesh, &mut data, pairs)?;
    } else {
        write(mesh, &mut data, format)?;
    }
    std::fs::write(path, data)?;
    Ok(())
}

#[cfg(test)]
pub(crate) mod fixtures {
    use super::*;

    /// Two triangles of the unit square, the second tagged as the box face z-.
    pub fn square() -> Mesh {
        Mesh {
            points: vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.5]],
            cell_type: CellType::Triangle,
            cells: vec![0, 1, 2, 0, 2, 3],
            regions: vec![0, 5],
            ..Mesh::default()
        }
    }

    /// One tetrahedron in region 0, with its four outward boundary triangles:
    /// the slanted wall, then the faces z-, y- and x-.
    pub fn tetrahedron() -> Mesh {
        Mesh {
            points: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 0.5]],
            cell_type: CellType::Tet4,
            cells: vec![0, 1, 2, 3],
            regions: vec![0],
            boundary: vec![[1, 2, 3], [0, 2, 1], [0, 1, 3], [0, 3, 2]],
            boundary_tags: vec![0, 5, 3, 1],
            ..Mesh::default()
        }
    }

    /// Two tetrahedra of regions 3 and 7 on either side of the plane z = 0, with
    /// their interface face and the boundary of the pair, all tagged as wall.
    pub fn two_regions() -> Mesh {
        Mesh {
            points: vec![
                [0., 0., 0.],
                [1., 0., 0.],
                [0., 1., 0.],
                [0., 0., 1.],
                [0., 0., -1.],
            ],
            cell_type: CellType::Tet4,
            cells: vec![0, 1, 2, 3, 0, 2, 1, 4],
            regions: vec![3, 7],
            boundary: vec![
                [1, 2, 3],
                [0, 1, 3],
                [0, 3, 2],
                [2, 1, 4],
                [0, 2, 4],
                [0, 4, 1],
            ],
            boundary_tags: vec![0; 6],
            interfaces: vec![[0, 2, 1]],
            interface_regions: vec![[3, 7]],
        }
    }

    /// One quadratic tetrahedron with straight edges and its boundary triangles.
    pub fn quadratic() -> Mesh {
        let corners = [[0., 0., 0.], [2., 0., 0.], [0., 2., 0.], [0., 0., 2.]];
        let mut points = corners.to_vec();
        for [a, b] in TET10_EDGES {
            points.push(std::array::from_fn(|k| {
                0.5 * (corners[a][k] + corners[b][k])
            }));
        }
        Mesh {
            points,
            cell_type: CellType::Tet10,
            cells: (0..10).collect(),
            regions: vec![NO_REGION],
            boundary: vec![[1, 2, 3], [0, 2, 1], [0, 1, 3], [0, 3, 2]],
            boundary_tags: vec![0, 5, 3, 1],
            ..Mesh::default()
        }
    }

    pub fn written(mesh: &Mesh, format: Format) -> Vec<u8> {
        let mut data = Vec::new();
        write(mesh, &mut data, format).unwrap();
        data
    }

    pub fn text(mesh: &Mesh, format: Format) -> String {
        String::from_utf8(written(mesh, format)).unwrap()
    }
}

#[cfg(test)]
mod tests {
    use super::fixtures::*;
    use super::*;

    #[test]
    fn formats_follow_extensions() {
        let cases = [
            ("part.vtu", Some(Format::Vtu)),
            ("a/b/part.VTU", Some(Format::Vtu)),
            ("part.inp", Some(Format::Abaqus)),
            ("part.dat", Some(Format::Tecplot)),
            ("part.TEC", Some(Format::Tecplot)),
            ("part.stl", None),
            ("part.step", None),
            ("part", None),
        ];
        for (name, format) in cases {
            assert_eq!(Format::from_path(Path::new(name)), format, "{name}");
        }
    }

    #[test]
    fn numbers_read_back_exactly() {
        for (value, text) in [
            (0., "0"),
            (1., "1"),
            (-0.5, "-0.5"),
            (0.1, "0.1"),
            (1e-7, "1e-7"),
            (2.5e20, "2.5e20"),
            (123456.789, "123456.789"),
        ] {
            assert_eq!(Number(value).to_string(), text);
        }
        for value in [1. / 3., 1e-300, 6.02214076e23, -7.0e-6, f64::MAX] {
            let text = Number(value).to_string();
            assert_eq!(text.parse::<f64>().unwrap(), value, "{text}");
        }
    }

    #[test]
    fn inconsistent_meshes_are_refused() {
        let mut data = Vec::new();
        let mut bad = square();
        bad.cells.push(0);
        assert!(matches!(
            write(&bad, &mut data, Format::Vtu),
            Err(Error::InvalidMesh(_))
        ));
        let mut bad = square();
        bad.cells[0] = 4;
        assert!(write(&bad, &mut data, Format::Vtu).is_err());
        let mut bad = square();
        bad.regions.pop();
        assert!(write(&bad, &mut data, Format::Vtu).is_err());
        let mut bad = square();
        bad.points[0][0] = f64::NAN;
        assert!(write(&bad, &mut data, Format::Vtu).is_err());
        let mut bad = tetrahedron();
        bad.boundary_tags.pop();
        assert!(write(&bad, &mut data, Format::Abaqus).is_err());
        let mut bad = two_regions();
        bad.regions.clear();
        assert!(write(&bad, &mut data, Format::Abaqus).is_err());
        assert!(data.is_empty());
    }

    #[test]
    fn files_are_written_in_the_format_of_their_extension() {
        let directory =
            std::env::temp_dir().join(format!("meshers-io-test-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        let mesh = two_regions();
        for (name, format) in [
            ("pair.vtu", Format::Vtu),
            ("pair.inp", Format::Abaqus),
            ("pair.dat", Format::Tecplot),
            ("pair.tec", Format::Tecplot),
        ] {
            let path = directory.join(name);
            write_file(&mesh, &path, None).unwrap();
            assert_eq!(
                std::fs::read_to_string(&path).unwrap(),
                text(&mesh, format),
                "{name}"
            );
        }
        // An explicit format overrides the extension.
        let path = directory.join("pair.txt");
        write_file(&mesh, &path, Some(Format::Abaqus)).unwrap();
        assert_eq!(
            std::fs::read_to_string(&path).unwrap(),
            text(&mesh, Format::Abaqus)
        );
        for name in ["pair.xyz", "pair.stl"] {
            assert!(matches!(
                write_file(&mesh, directory.join(name), None),
                Err(Error::Unsupported(_))
            ));
        }
        assert!(matches!(
            write_file(&mesh, directory.join("missing").join("pair.vtu"), None),
            Err(Error::Io(_))
        ));
        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn refused_writes_leave_existing_files_unchanged() {
        let directory =
            std::env::temp_dir().join(format!("meshers-io-refused-{}", std::process::id()));
        std::fs::create_dir_all(&directory).unwrap();
        // A boundary triangle that is no face of a cell fails the Abaqus writer
        // after it has written the nodes and elements.
        let mut halfway = two_regions();
        halfway.boundary[0] = [1, 3, 4];
        for (name, mesh) in [
            ("quadratic.dat", quadratic()),
            ("square.inp", square()),
            ("halfway.inp", halfway),
        ] {
            let path = directory.join(name);
            std::fs::write(&path, b"previous contents\n").unwrap();
            assert!(write_file(&mesh, &path, None).is_err(), "{name}");
            assert_eq!(
                std::fs::read(&path).unwrap(),
                b"previous contents\n",
                "{name}"
            );
        }
        std::fs::remove_dir_all(&directory).unwrap();
    }
}
