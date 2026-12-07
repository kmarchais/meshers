---
icon: lucide/house
hide:
  - toc
---

# Tetrahedral mesh explorer

Meshers builds verified tetrahedral and hexahedral meshes directly on the CPU from **implicit scalar fields (F-rep)** or **STEP / IGES CAD solids**. Try a live WebAssembly mesh below—drag to orbit, scroll to zoom, and use the cutaway slider to inspect interior walls.

<div class="explorer-example">
<div>
<div class="mesh-lab">
  <div class="mesh-stage">
    <img class="mesh-poster" src="assets/explorer-gyroid.webp" alt="Gyroid sheet with triangulated walls and box caps">
    <canvas tabindex="0" aria-label="3D mesh. Drag or use arrow keys to rotate. Use plus and minus to zoom." hidden></canvas>
    <div class="mesh-key"><span>Implicit wall</span><span>Box cap</span></div>
  </div>
  <form class="mesh-controls">
    <h2>Mesh settings</h2>
    <fieldset class="mesh-fields">
      <legend>Implicit field</legend>
      <div class="mesh-segments">
        <label><input type="radio" name="field" value="0" checked><span>Gyroid</span></label>
        <label><input type="radio" name="field" value="1"><span>Schwarz P</span></label>
        <label><input type="radio" name="field" value="2"><span>Diamond</span></label>
        <label><input type="radio" name="field" value="3"><span>Graded</span></label>
      </div>
    </fieldset>
    <div class="mesh-slider">
      <label for="mesh-cells">Cells per axis</label><output for="mesh-cells">10</output>
      <input id="mesh-cells" type="range" min="6" max="16" value="10">
    </div>
    <div class="mesh-slider">
      <label for="mesh-width">Band half-width</label><output for="mesh-width">0.50</output>
      <input id="mesh-width" type="range" min="0.30" max="0.80" step="0.05" value="0.50">
    </div>
    <div class="mesh-slider">
      <label for="mesh-slice">Cutaway slice</label><output for="mesh-slice">Full</output>
      <input id="mesh-slice" type="range" min="15" max="100" step="1" value="100">
    </div>
    <div class="mesh-display">
      <label class="mesh-switch"><input id="mesh-lines" type="checkbox" checked><span>Triangle edges</span></label>
      <button type="button" id="mesh-reset" disabled>Reset view</button>
    </div>
  </form>
  <p class="mesh-status" role="status">Preparing the 3D view…</p>
</div>
<noscript>Enable JavaScript to rotate and regenerate the mesh.</noscript>
</div>

<div class="language-python highlight"><pre><code id="mesh-code"><span class="kn">import</span> <span class="mesh-module">meshers</span> <span class="k">as</span> <span class="mesh-module">mrs</span>

mesh = <span class="mesh-module">mrs</span>.<span class="nf">generate</span>(
    <span class="s2" data-param="field">"gyroid"</span>,
    cells=<span class="mi" data-param="cells">10</span>,
    band=(-<span class="mf" data-param="width">0.5</span>, <span class="mf" data-param="width">0.5</span>),
    periodic=<span data-param="periodic">(True, True, True)</span>,
    geometry_tolerance=<span class="mf">0.05</span>,
    optimize_passes=<span class="mi">2</span>,
    threads=<span class="mi">0</span>,
)</code></pre></div>
</div>

## How Meshers works

<ol class="mesh-pipeline">
  <li><strong>1. Define geometry</strong>Write a scalar field (JIT-compiled with Cranelift) or load a STEP / IGES solid via bundled OCCT 8.0.2.<br><a href="course-fields/">Fields</a> · <a href="cad/">CAD</a></li>
  <li><strong>2. Cut or sweep</strong>Clip a body-centred cubic tetrahedron lattice on the zero set, or sweep a recognized CAD profile.<br><a href="course-cutting/">BCC cutting</a> · <a href="cad/">CAD routes</a></li>
  <li><strong>3. Adapt &amp; polish</strong>Refine curved walls to chord-sag tolerance, coarsen flat regions, and lift poor tetrahedra with MMG-style swaps.<br><a href="course-adaptation/">Adaptation</a> · <a href="quality/">Quality</a></li>
  <li><strong>4. Constrain &amp; curve</strong>Preserve named intersections, pair periodic faces node-for-node, or elevate to curved Tet10.<br><a href="course-constraints/">Constraints</a> · <a href="course-quadratic/">Tet10</a></li>
  <li><strong>5. Export &amp; solve</strong>Read NumPy arrays directly or write VTKHDF for finite element solvers and check convergence.<br><a href="solver-verification/">FEA checks</a></li>
</ol>

## Choose your entry point

| Goal | Call | Guide |
| --- | --- | --- |
| TPMS sheet, graded lattice, or custom F-rep | `meshers.generate("gyroid", band=(-0.5, 0.5), cells=12, periodic=(True,)*3)` | [Quickstart](getting-started.md) · [Fields](fields.md) |
| STEP or IGES solid with preserved CAD face tags | `meshers.generate_cad("part.step", size=0.5, method="auto")` | [STEP & IGES CAD](cad.md) |
| Intersecting implicit solids with named cut faces | `meshers.generate_intersection(fields, cells=12)` | [Intersections](intersections.md) |
| Curved quadratic elements for higher FEA accuracy | `meshers.generate(..., order=2, curved_fit=True)` | [Curved Tet10](course-quadratic.md) |

## Project scope

| Status | What you can mesh today |
| --- | --- |
| **Implicit volume meshing** | Tet4 and curved Tet10 for scalar fields, bands, graded sheets, periodic unit cells, and named intersections. Optional curvature-driven adaptation and Tet4 seed re-adaptation. [Fields](fields.md) · [Adaptation](course-adaptation.md) |
| **STEP & IGES CAD meshing** | Ten native Rust/OCCT 8.0.2 methods (`prism`, `graded-prism`, `lattice-prism`, `annular`, `annular-hex8`, `revolution`, `polyhedral`, `orthogonal`, `mapped`, `mapped-hex8`), `method="auto"` routing, and optional `gmsh`. [CAD guide](cad.md) |
| **Experimental surfaces** | Direct triangle extraction in surface-enabled builds; uniform quad extraction in Rust. [Surface methods](course-surfaces.md) |

See the [roadmap](roadmap.md) for planned FEA capabilities and [open benchmark targets](benchmark-gaps.md).

## Explore the guides

<div class="mesh-gallery" markdown="1">

[![Tetrahedral sphere boundary](assets/sphere.svg) **Generate your first mesh**](getting-started.md)

[![Named planar cut through a sphere](assets/cut-sphere.svg) **Label an intersection**](intersections.md)

[![Displacement and energy convergence](assets/playground/displacement.svg) **Verify a finite element solution**](solver-verification.md)

[![Gyroid cutaway colored by tetrahedron quality](assets/gyroid-quality-section.webp) **Inspect boundary quality**](quality.md)

</div>

<script type="module" src="assets/explorer.js"></script>
