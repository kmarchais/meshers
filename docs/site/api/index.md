---
icon: lucide/book-open
---

# Choose an interface

Start with the input and the result you need. These pages describe the repository checkout. Check the installed version before using a new entry point.

| Task | Entry point | What to keep |
| --- | --- | --- |
| Mesh an implicit solid | [Python](python.md) `meshers.generate` or [Rust](rust.md) `implicit::generate` | Points, tetrahedra, boundary tags and periodic pairs |
| Mesh a STEP or IGES solid | [CAD guide](../cad.md#choose-a-construction) · [Python](python.md#cad-solids) · [Rust](rust.md) | Millimetres, original face numbers and the selected construction |
| Extract a tagged CAD surface | [Python](python.md) `generate_cad_surface` or [Rust](rust.md) `meshers_cad::generate_surface` | Triangles, face tags and sampled errors against the seed |
| Supply callbacks or particle packings | [C and C++](../c-api.md) · [Rust fields](../particle-packings.md) | Handle lifetimes, material labels and interface orientation |
| Adapt tagged triangles | [C interface](../c-api.md) `meshers_remesh_patches` or [Rust](rust.md) `patch_remesh` | Patch boundaries, tolerance and feature angle |
| Reproduce the explorer | [WebAssembly](wasm.md) | Boundary arrays and volume statistics. The browser interface does not export volume connectivity. |

## Check a result before exporting

1. Verify units, element order and index conventions. Confirm that each requested region is present.
2. Inspect [orientation, shape and wall coverage](../quality.md). For CAD, distinguish the seed mesh from the exact solid.
3. Reopen the exported mesh. Check that the solver reads the right faces, material labels and periodic pairs.

[First Python mesh](../getting-started.md) · [Examples](../examples.md) · [Build from source](../contributing.md)
