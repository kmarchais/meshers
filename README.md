<h1 align="center"><img src="docs/site/assets/mark.svg" width="36" alt=""> Meshers</h1>

<p align="center"><strong>Finite element meshes from implicit geometry, particle packings and CAD solids</strong></p>

<p align="center">
  <a href="docs/site/api/rust.md"><img src="docs/readme/rust.svg" width="20" alt="">&nbsp;Rust</a> &nbsp;
  <a href="docs/site/api/python.md"><img src="docs/readme/python.svg" width="20" alt="">&nbsp;Python</a> &nbsp;
  <a href="docs/site/c-api.md"><img src="docs/readme/c.svg" width="20" alt="">&nbsp;C</a> &nbsp;
  <a href="crates/meshers-capi/README.md"><img src="docs/readme/cplusplus.svg" width="20" alt="">&nbsp;C++</a> &nbsp;
  <a href="https://github.com/kmarchais/meshers/pull/23"><img src="docs/readme/webassembly.svg" width="20" alt="">&nbsp;WebAssembly&nbsp;(explorer&nbsp;preview)</a>
</p>

![Meshers output from left to right. A periodic gyroid with orange boundary caps, a plate with two tagged bores and a tube with a hexahedral mesh.](docs/readme/meshers.webp)

<p align="center">
  <a href="https://kmarchais.github.io/meshers/"><strong>Documentation</strong></a> ·
  <a href="docs/site/performance.md">Benchmarks</a> ·
  <a href="CONTRIBUTING.md">Contributing</a>
</p>

Meshers is a multithreaded Rust library with Python bindings and a C interface for C and C++. We use benchmarks to reduce meshing time while preserving small features, boundary labels and element quality.

## What you can mesh

- **Implicit geometry.** Generate linear or quadratic tetrahedra from built-in TPMS fields or your own functions. Vary the thickness of a gyroid sheet, pair nodes across periodic faces or preserve the edges of [intersecting surfaces](docs/site/intersections.md).
- **CAD solids.** Import a watertight STEP or IGES solid and use its face numbers to apply loads and restraints. [Supported shapes](docs/site/cad.md#choose-a-construction) include prisms, concentric tubes and ring tori. For tubes, choose tetrahedra or hexahedra.
- **Particle packings.** Mesh the particles or the space between them. [Region labels and interface faces](docs/site/particle-packings.md) distinguish individual particles, including across periodic seams.
- **Triangle surfaces.** [Remesh tagged patches](docs/site/c-api.md) while preserving sharp edges between faces. Refine curved regions to a specified tolerance.

## Inspect a solver result

[Inspect Tet4 selections](docs/agent-meshing.md) from Rust, Python, C or C++. An optional MCP adapter shares the same operations with an agent. The host retains the mesh and raw fields.

## What we measure

A mesh that takes seconds to generate can still be expensive to solve. We track generation time and peak memory alongside [geometry error and element quality](docs/site/quality.md). For finite element studies, we compare total time at the same accuracy.

The [Schwarz P benchmark](demos/solver/release-wheel/schwarz-matched-cost-20261118/README.md) compares two ways to mesh the same periodic solid. It includes export, geometry checks and 12 elasticity solves, with a 1% stiffness target against a shared reference.

Meshers is [MIT licensed](LICENSE). Python distributions include license notices for bundled dependencies.
