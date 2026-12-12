---
icon: lucide/shapes
---

# What can I mesh?

<div class="study-strip">
  <a href="../fields/"><img src="assets/fields/gyroid.webp" alt="Gyroid sheet"><strong>Implicit fields</strong></a>
  <a href="../cad/"><img src="assets/playground/tube.svg" alt="Tube with hexahedral cells"><strong>STEP and IGES</strong></a>
  <a href="../particle-packings/"><img src="assets/playground/regions.svg" alt="Three labeled particles"><strong>Particles</strong></a>
</div>

| Input | Result | Limits |
| --- | --- | --- |
| [Implicit field](course-fields.md) | Linear or quadratic tetrahedra, including periodic sheets and graded fields | A thin feature can fit between samples. [Try changing the grid](sampling.md). |
| [Intersections](intersections.md) | Volume cells with named walls and constrained edges | Check the active constraint limit in your build. |
| [Particle packings](particle-packings.md) | Tagged regions and interface faces from spheres or sampled fields | Particles with a shared ID form one region. |
| [STEP or IGES](cad.md#choose-a-construction) | Tetrahedra for supported shapes, hexahedra for tubes and selected six-face solids | One watertight solid in millimetres. Arbitrary trimmed solids remain unsupported. |
| [CAD surface](cad.md#mesh-a-supported-cad-surface) | Triangles with the imported face numbers | The sampled tolerance refers to the native seed. Check the original CAD independently. |
| [Tagged triangles](c-api.md) | Remeshed triangles that follow patch boundaries | The input tessellation bounds the available detail. |
| [Implicit surfaces](course-surfaces.md) | Triangle or quadrilateral faces | The Python triangle build and Rust quad extractor are experimental. |

Meshers generates cells in Rust. Open CASCADE reads the CAD geometry. External meshers enter the [comparison studies](benchmark-index.md), where both routes must pass the same checks.

[Choose an API](api/index.md) · [Check a mesh before solving](quality.md)

## Current work on implicit solids

| Open target | What would count as progress |
| --- | --- |
| Preserve thin walls, gaps and cavities | Recover the feature or reject the unresolved mesh. Check material **and void** at known points, then measure volume and wall distance in both directions. [Lost-cavity replay](benchmark-gaps.md#reproduce-the-lost-cavity) |
| Improve Tet4 elasticity convergence | Reach the 2% worst energy-error target on the gyroid and BCC lattice after geometry admission. [Refinement results](benchmark-index.md#geometry-and-solver-studies) |

## Next FEA capabilities

<details markdown="block"><summary>Planned features and first benchmarks</summary>

These three priorities are **planned**. Each starts with a small problem whose result can be checked independently.

| Priority | First milestone | Benchmark |
| --- | --- | --- |
| **1. Multi-material interfaces** | Mesh two bonded layers with shared interface faces and preserve material IDs through export. | Check each layer’s volume. Load equal-thickness layers in series with zero Poisson ratio and Young’s moduli 1 and 4. The effective axial modulus should be **1.6**, their harmonic mean. |
| **2. Solver-driven refinement and solution transfer** | Solve, estimate local error, mark cells, adapt and transfer the solution. Preserve loads and boundary labels across the cycle. | Transfer a linear field exactly up to roundoff. On a problem with a localized stress gradient, compare adaptive and uniform refinement at the same energy error. Count free DOFs and time the full cycle. |
| **3. Directional sizing and hybrid meshes** | Resolve a thin layer across its thickness with wedges or swept hexes. Connect quad faces to a tetrahedral region through pyramids. | Check positive orientation and matching interface faces. Run an affine patch test across the transition, then compare node count and time at matched FEA error against Tet4. |

</details>

## Longer-term geometry and element support

- **General CAD/BRep meshing.** Extend beyond the supported constructions to arbitrary curved STEP/IGES solids without falling back to external meshers.
- **Production triangle and quad surfaces.** Compare direct extraction on the same wall and crease. Measure face count and time at matched boundary distance after topology checks.
- **General hex volume meshing.** Extend beyond `annular-hex8` and `mapped-hex8` to more general solids. Compare curved-boundary fit and solver error with Tet4 and Tet10 on the same geometry.

[Proposed benchmark designs](benchmark-index.md#benchmarks-to-add)
