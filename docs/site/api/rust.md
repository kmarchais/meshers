# Rust API

[Mesh a STEP or IGES solid from Rust](../cad.md#run-the-same-mesher-from-python-or-rust).

Use `meshers-core` for implicit solids and `meshers-cad` for STEP and IGES exchange. `meshers-io` writes meshes to standard files, and `meshers-capi` is the [C interface](../c-api.md). [Core reference](../rust/meshers_core/index.html) · [CAD reference](../rust/meshers_cad/index.html) · [File format reference](../rust/meshers_io/index.html)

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

## Experimental point-set Delaunay

`meshers_core::delaunay::generate(&points, 4, 100_000)?` returns the convex hull as outward triangles and a Tet4 filling. Four workers can scan cell conflicts in parallel. Each insertion commits serially. The last argument bounds live cells. The input must contain four noncoplanar points and no duplicates.

Start with the origin and three unit axis points. Insert (0.25, 0.25, 0.25). Its position inside the circumsphere removes the initial cell. Joining the point to its four faces gives four tetrahedra with unchanged exterior. A point on a hull face splits the face instead of adding a zero-volume cell. [Rust implementation](https://github.com/kmarchais/meshers/blob/main/crates/meshers-core/src/delaunay.rs)

The search scans all live cells per point. It preserves vertex indices but supplies no size field, CAD constraints or sliver removal. Convex hull generation fills holes. See the [serial and parallel measurements](https://github.com/kmarchais/meshers/blob/main/benchmarks/delaunay.md).

## Optional GPU sampling

The standalone [CUDA Fourier adapter](https://github.com/kmarchais/meshers/blob/main/crates/meshers-cuda/README.md) implements `implicit::ScalarField` for batches of sine waves. It uploads coefficients once. For example, a single x wave with frequency 2π and amplitude 0.4 evaluates to 0.4 at x = 0.25. Samples in large batches run on the GPU. The CPU constructs the tetrahedra and checks the boundary. [Timing and geometry comparisons](https://github.com/kmarchais/meshers/blob/main/benchmarks/cuda-fourier.md) include initialization costs.
