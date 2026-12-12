---
icon: lucide/cylinder
---

# How round is a meshed tube?

A tube has circular rims. A mesh of eight-node hexahedra connects neighboring points on each rim with straight edges. Every corner can sit on the circle while the middle of every edge falls inside it.

<figure class="guide-figure study" data-guide="sweep">
  <div class="guide-diagram"><img src="assets/playground/sweep.svg" alt="Three layers of hexahedra surround a bore. In section the twelve straight edges fall inside the exact circle."></div>
  <div class="guide-control mesh-slider"><label for="sectors">Sectors around the rim</label><output for="sectors"></output><input id="sectors" type="range" min="6" max="64" step="2" value="12"></div>
  <div class="guide-control mesh-slider"><label for="layers">Axial layers</label><output for="layers"></output><input id="layers" type="range" min="1" max="10" value="3"></div>
  <figcaption>Orange marks the bore. The section compares its exact circle with the straight edges of the mesh. The gap is largest at the midpoint of each edge.</figcaption>
</figure>

## Which direction needs more cells?

- **Double the layers from 3 to 6.** The element count doubles. The bore has the same polygonal cross section, so the gap stays fixed.
- **Set 12 sectors, then 24.** The maximum gap drops from 0.102 mm to 0.026 mm. This time the extra cells refine the curve.

For radius *r* and *n* equal sectors, the midpoint lies at distance *r* cos(π / *n*) from the axis. Subtract that from *r* to get the gap. This is the [chord error](course-adaptation.md) for a circular arc.

## From CAD faces to cells

The example uses a 3 mm bore radius, a 5 mm outer radius and two radial rows. Sweep each quadrilateral between consecutive layers to make one hexahedron. The last sector shares its nodes with the first. The inner faces keep the bore's tag so a solver can apply pressure there.

This construction assumes concentric circular rims with aligned seams. Meshers reads a watertight STEP or IGES solid, checks its shape and preserves the imported face numbers. The [CAD guide](cad.md#choose-a-construction) lists which shapes admit each construction. For a surface alone, [remesh the tagged skin](cad.md#mesh-a-supported-cad-surface) and check it against the original CAD.

[Next, check the solution under refinement](course-verification.md)

<script type="module" src="assets/guide-controls.js"></script>
