---
icon: lucide/scaling
---

# Spend elements where curvature requires them

Along a flat face, one long edge can follow the wall exactly. On a curve, that edge cuts across the material. Try doubling its length and watch the gap grow.

<div class="guide-pair" markdown="block">

<figure class="guide-figure" data-guide="sag">
  <div class="guide-diagram"><img src="assets/playground/sag.svg" alt="An arc, its chord and the maximum separation between them"></div>
  <div class="guide-control mesh-slider"><label for="setting">Chord length</label><output for="setting"></output><input id="setting" type="range" min="8" max="95" value="60"></div>
  <figcaption>Exact circle construction. The dashed segment measures the largest gap between the arc and its straight chord.</figcaption>
</figure>

<div markdown="block">

| Set chord length h | Read the sag on the unit circle |
| --- | ---: |
| 1.20 | 0.200 |
| 0.60 | 0.046 |

**Try it:** halve the chord. The gap shrinks by more than half.

- **Exact circle:** sag = `1 − √(1 − h²/4)`.
- **Mesh estimate:** edge length × angle between vertex normals / 6. Shorten boundary edges where sag exceeds tolerance.

</div>
</div>

## Change a neighbourhood

| Local move | Effect |
| --- | --- |
| Split a long edge | Insert a node and retriangulate the incident cells to resolve detail. |
| Collapse a short edge | Remove a node when the remaining cells and constraints allow it. |
| Swap connectivity | Change which tetrahedra fill a cavity to improve shape. |
| Relocate a vertex | Improve neighbouring shapes. Project constrained motion back onto the wall or feature. |

## Is a third tetrahedron worth it?

<figure class="guide-figure study" data-guide="swap">
  <div class="guide-diagram"><img src="assets/playground/swap.svg" alt="Replacing the shared triangle with an edge raises the minimum gamma from 0.334 to 0.417 at height 0.25."></div>
  <div class="guide-control mesh-slider"><label for="tip-height">Height of each tip</label><output for="tip-height"></output><input id="tip-height" type="range" min="10" max="100" value="25"></div>
  <figcaption>Replace the orange face with an edge joining the tips. Both fillings have the same six outer triangles at each height. A higher γ means a better worst cell.</figcaption>
</figure>

At **0.25**, three cells win. Raise the tips until two win instead. A repair must also preserve orientation and periodic pairs.

<details markdown="block"><summary>How the scores are calculated</summary>

The shared equilateral triangle has circumradius 1. Each filling consists of congruent tetrahedra. For each cell, γ is √24 times the inradius divided by the longest edge. This is the [cavity repair](cad.md#improve-an-existing-tet4-patch-in-rust) metric. The explorer uses a [volume-based score](quality.md).

</details>

[2–3 swap](https://github.com/kmarchais/meshers/blob/main/crates/meshers-core/src/tet_adapt.rs) · [Recovery search](https://github.com/kmarchais/meshers/blob/main/crates/meshers-core/src/optimize.rs)

**Test shape independently:** filter the [gyroid cutaway](quality.md) to its lowest scores. A sliver encloses little volume for its edge lengths.

## Refine to a budget

| Keep fixed | Where refinement acts |
| --- | --- |
| Periodic correspondence | Bisect all periodic copies of a selected surface edge together. |
| Boundary triangles | Add interior nodes up to the node budget. |
| Neighbour coordinates during scoring | Evaluate vertex moves with disjoint incident cells in parallel. |

[Surface and interior refinement](https://github.com/kmarchais/meshers/blob/main/crates/meshers-core/src/adaptive.rs)

**Next:** [Constrain and pair the boundaries](course-constraints.md).

<script type="module" src="assets/guide-controls.js"></script>
