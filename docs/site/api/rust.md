# Rust API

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

## CPU workers

`implicit::Options::default()` and `GyroidOptions::default()` select CPU workers automatically. For a grid of `cells`, `meshers_core::automatic_threads(cells)` returns the worker limit. The limit accounts for the available CPUs, the size of an enclosing Rayon pool and the size of the grid. A small batch can stay on the calling thread. Set `threads: 1` for serial evaluation, `threads: 0` for legacy update ordering or a fixed limit up to 256 to share a machine with other jobs.

The implicit mesher shares one pool between sampling and optimization. It preserves point order when splitting the field into batches. A `ScalarField` implementation that owns a device or must receive intact batches can return `false` from `parallel_batches()`. Retained intersections and plane constraints keep their single-worker geometry path. GPUs require a separate adapter and an explicit request.

Use `meshers_core::fourier::Fourier::new(modes)` for a sum of sines. Each row gives the three wave vector components, phase in radians and amplitude. The field supplies analytic gradients.

## CAD

The CPU core runs independently of Python, VTK and CAD runtimes. For CAD, link `meshers-cad` with Open CASCADE and call `meshers_cad::generate` with a file path and meshing options. The result owns its points, connectivity and CAD boundary tags. [SDK setup and tube example](https://github.com/kmarchais/meshers/blob/main/crates/meshers-cad/README.md)
