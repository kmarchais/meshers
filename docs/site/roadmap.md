---
icon: lucide/route
---

# Meshers roadmap

Last reviewed **7 December 2026**. [Available and experimental features](index.md#project-scope) · [Benchmark index](benchmark-index.md)

## Recently shipped

| Capability | Delivered | Evidence |
| --- | --- | --- |
| **STEP and IGES CAD meshing** | 10 native Rust/OCCT methods (`prism`, `graded-prism`, `lattice-prism`, `annular`, `annular-hex8`, `revolution`, `polyhedral`, `orthogonal`, `mapped`, `mapped-hex8`, plus `method="auto"` and optional `gmsh`), bundled with Open CASCADE 8.0.2 in cross-platform wheels. | [PR #33](https://github.com/kmarchais/meshers/pull/33) · [PR #41](https://github.com/kmarchais/meshers/pull/41) · [CAD guide](cad.md) |
| **8-cell seeded spinodoid coverage** | Grazing-cap projection fallback unblocks cap-adjacent wall refinement; all seven historical Microgen implicit solids now pass the original smoke limits from an 8-cell starting grid. | [PR #42](https://github.com/kmarchais/meshers/pull/42) · [Issue #4](https://github.com/kmarchais/meshers/issues/4) |
| **Performance and adaptation speed** | Cranelift JIT CSE/sincos, batched clipping, analytic optimizer, and faster tet adaptation. | [PR #37](https://github.com/kmarchais/meshers/pull/37) · [PR #38](https://github.com/kmarchais/meshers/pull/38) · [PR #39](https://github.com/kmarchais/meshers/pull/39) · [PR #40](https://github.com/kmarchais/meshers/pull/40) |

## Current work on implicit solids

| Open target | What would count as progress |
| --- | --- |
| Preserve thin walls, gaps and cavities | Recover the feature or reject the unresolved mesh. Check material **and void** at known points, then measure volume and wall distance in both directions. [Lost-cavity replay](benchmark-gaps.md#reproduce-the-lost-cavity) |
| Improve Tet4 elasticity convergence | Reach the 2% worst energy-error target on the gyroid and BCC lattice after geometry admission. [Refinement results](benchmark-index.md#geometry-and-solver-studies) |

## Next FEA capabilities

These three priorities are **planned**. Each starts with a small problem whose result can be checked independently.

| Priority | First milestone | Benchmark |
| --- | --- | --- |
| **1. Multi-material interfaces** | Mesh two bonded layers with shared interface faces and preserve material IDs through export. | Check each layer’s volume. Load equal-thickness layers in series with zero Poisson ratio and Young’s moduli 1 and 4. The effective axial modulus should be **1.6**, their harmonic mean. |
| **2. Solver-driven refinement and solution transfer** | Solve, estimate local error, mark cells, adapt and transfer the solution. Preserve loads and boundary labels across the cycle. | Transfer a linear field exactly up to roundoff. On a problem with a localized stress gradient, compare adaptive and uniform refinement at the same energy error. Count free DOFs and time the full cycle. |
| **3. Directional sizing and hybrid meshes** | Resolve a thin layer across its thickness with wedges or swept hexes. Connect quad faces to a tetrahedral region through pyramids. | Check positive orientation and matching interface faces. Run an affine patch test across the transition, then compare node count and time at matched FEA error against Tet4. |

## Longer-term geometry and element support

- **General CAD/BRep meshing.** Extend beyond the ten structured/swept native routes to arbitrary curved STEP/IGES solids without falling back to external meshers.
- **Production triangle and quad surfaces.** Compare direct extraction on the same wall and crease. Measure face count and time at matched boundary distance after topology checks.
- **General hex volume meshing.** Extend beyond `annular-hex8` and `mapped-hex8` to more general solids. Compare curved-boundary fit and solver error with Tet4 and Tet10 on the same geometry.

[Proposed benchmark designs](benchmark-index.md#benchmarks-to-add)
