---
icon: simple/rust
---

# Rust API

<ol class="mesh-flow">
  <li><strong>ScalarField</strong>Evaluate the implicit function</li>
  <li><strong>Options</strong>Set the region and sampling grid</li>
  <li><strong>Output</strong>Inspect the mesh and diagnostics</li>
</ol>

[Mesh a STEP or IGES solid from Rust](../cad.md#run-the-same-mesher-from-python-or-rust).

Use `meshers-core` for implicit solids and `meshers-cad` for STEP and IGES exchange. [Core reference](../rust/meshers_core/index.html) · [CAD reference](../rust/meshers_cad/index.html)

Pass a closure to `implicit::generate` for numerical gradients. Implement `implicit::ScalarField` to supply gradients or batched evaluation.

```rust
use meshers_core::implicit::{generate, Options};

fn main() -> Result<(), meshers_core::MeshingError> {
    let field = |p: [f64; 3]| {
        (p[0] - 0.5).powi(2) + (p[1] - 0.5).powi(2)
            + (p[2] - 0.5).powi(2) - 0.3_f64.powi(2)
    };
    let output = generate(&field, Options::default())?;
    println!("{} tetrahedra", output.mesh.tets.len());
    Ok(())
}
```

The CPU core runs independently of Python, VTK and CAD runtimes. For CAD, link `meshers-cad` with Open CASCADE and call `meshers_cad::generate` with a file path and meshing options. The result owns its points, connectivity and CAD boundary tags. [SDK setup and tube example](https://github.com/kmarchais/meshers/blob/main/crates/meshers-cad/README.md)
