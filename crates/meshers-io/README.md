# Meshers file formats

`meshers-io` writes triangle and tetrahedral meshes to standard files. It has no dependency and forbids unsafe code.

| Format | Extension | Write |
|---|---|---|
| VTK XML unstructured grid | `.vtu` | ASCII, triangle, Tet4 and Tet10 cells, regions as cell data and tagged faces as field data |
| Abaqus input | `.inp` | `C3D4` or `C3D10`, element sets, node sets, surfaces |
| Tecplot ASCII | `.dat`, `.tec` | triangles or linear tetrahedra, one `FEPOINT` zone per region |

The documentation of `Format` gives the mapping of regions, boundary tags and interfaces to each format.

```rust
use meshers_io::{CellType, Mesh, write_file};

fn main() -> Result<(), meshers_io::Error> {
    let mesh = Mesh {
        points: vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        cell_type: CellType::Tet4,
        cells: vec![0, 1, 2, 3],
        regions: vec![0],
        boundary: vec![[1, 2, 3], [0, 2, 1], [0, 1, 3], [0, 3, 2]],
        boundary_tags: vec![0, 5, 3, 1],
        ..Mesh::default()
    };
    write_file(&mesh, "tetrahedron.inp", None)?;
    write_file(&mesh, "tetrahedron.vtu", None)?;
    Ok(())
}
```

## Limits

- Files are written, not read.
- VTU field arrays preserve oriented corner indices. Each `boundary` tuple ends with its tag and each `interfaces` tuple ends with both region IDs. The volume cell count stays unchanged.
- The `.vtu` writer uses ASCII data arrays, which makes large files.
- The Tecplot writer uses the legacy point form, which has no quadratic tetrahedron: a `Tet10` mesh is refused. Each zone has its own nodes, so nodes on an interface are written once per region.
- Periodic node pairs are not written to any format.

## Run from the repository root

```sh
cargo test -p meshers-io
cargo clippy -p meshers-io --all-targets -- -D warnings
```
