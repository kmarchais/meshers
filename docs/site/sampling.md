---
icon: lucide/scan
---

# Where did the hole go?

A mesh can have well-shaped elements and still fill a hole that should be empty. The first question is whether any sample landed inside it.

<figure class="guide-figure study" data-guide="sampling">
  <div class="guide-diagram"><img src="assets/playground/sampling.svg" alt="The exact hole lies between four samples. The reconstructed section misses it entirely."></div>
  <div class="guide-control mesh-slider"><label for="density">Grid cells per side</label><output for="density"></output><input id="density" type="range" min="4" max="24" step="2" value="4"></div>
  <div class="guide-control mesh-slider"><label for="offset">Grid shift</label><output for="offset"></output><input id="offset" type="range" min="0" max="50" value="50"></div>
  <figcaption>The square has unit sides. The dashed circle marks the true boundary. Colored triangles show how much of the hole the samples recover.</figcaption>
</figure>

## Move the samples

1. Keep **4 cells** and shift the grid from **50% to 0%**. One point now falls in the hole. The solid has not moved.
2. Return the shift to **50%** and press **Play**. When does the hole first appear?
3. At **24 cells**, change the shift again. The area still changes slightly. The boundary cuts different edges on each grid.

## Why the first grid fails

The nearest point starts half a cell away in both directions. Its distance from the center is about 0.177, greater than the radius of 0.11. All four corners say “solid.” With eight cells, the distance falls to 0.088. Four points now say “void.”

This two-dimensional example splits each square into two triangles. Each vertex stores the squared distance to the center minus the squared radius. The figure interpolates those values along each edge and joins the zero crossings. The area readout sums the clipped polygons.

Meshers samples a three-dimensional lattice and [cuts tetrahedra](course-cutting.md). A small feature can also escape a three-dimensional grid. A distance check that starts on surviving faces alone cannot find a missing wall. Probe a known point in the void and check distances [in both directions](quality.md#geometry-measures).

[See a recorded cavity failure](benchmark-gaps.md#reproduce-the-lost-cavity) · [Next, change the thickness of a sheet](course-fields.md)

<script type="module" src="assets/guide-controls.js"></script>
