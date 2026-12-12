---
icon: lucide/activity
---

# How thick is a sheet?

A field assigns a number to every point. Keep the material between two values. Where the field changes faster, the wall gets thinner.

<div class="guide-pair" markdown="block">

<figure class="guide-figure" data-guide="band">
  <div class="guide-diagram"><img src="assets/playground/band.svg" alt="A band narrows from left to right around a horizontal zero contour"></div>
  <div class="guide-control mesh-slider"><label for="setting">Band half-width</label><output for="setting"></output><input id="setting" type="range" min="5" max="50" value="30"></div>
  <figcaption>Section through f(x, y) = (1 + x)y. The two walls lie at y = ±b/(1 + x).</figcaption>
</figure>

<div markdown="block">

| Region | Keep the point when |
| --- | --- |
| Solid | `f ≤ 0` |
| Sheet | `−b ≤ f ≤ b` |

1. Set the half-width **b = 0.45**.
2. Compare the left and right ends. The zero line stays fixed.
3. Read the physical thickness at **x = 0** (0.90) and **x = 2** (0.30).

</div>
</div>

[How Meshers evaluates fields](fields.md) · [Next, cut a tetrahedron](course-cutting.md)

<script type="module" src="assets/guide-controls.js"></script>
