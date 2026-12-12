---
title: Mesh explorer
hide:
  - navigation
  - toc
---

<div class="field-intro">
  <div class="plate-number">Interactive mesh explorer</div>
  <h1>From a field to a mesh</h1>
  <p>A gyroid is a surface that repeats in three directions. Give it thickness, then divide the solid into tetrahedra. How many cells do you need to capture the curves?</p>
</div>

<div class="mesh-lab">
  <div class="mesh-stage">
    <img class="mesh-poster" src="assets/explorer-gyroid.webp" alt="Gyroid sheet with triangulated walls and flat caps at the box faces">
    <canvas tabindex="0" aria-label="Drag or use arrow keys to rotate the mesh. Use plus and minus to zoom." hidden></canvas>
    <div class="view-label"><span id="mesh-name">Gyroid</span></div>
    <button id="mesh-spin" type="button" aria-pressed="false" disabled>Rotate</button>
    <div class="mesh-key"><span>Sheet wall</span><span>Box cap</span></div>
  </div>
  <form class="mesh-controls">
    <fieldset class="mesh-fields">
      <legend>Choose a field</legend>
      <div class="mesh-segments">
        <label><input type="radio" name="field" value="0" checked><span>Gyroid</span></label>
        <label><input type="radio" name="field" value="1"><span>Schwarz P</span></label>
        <label><input type="radio" name="field" value="2"><span>Diamond</span></label>
        <label><input type="radio" name="field" value="3"><span>Graded</span></label>
      </div>
    </fieldset>
    <div class="mesh-slider">
      <label for="mesh-cells">Grid cells per axis</label><output for="mesh-cells">10</output>
      <input id="mesh-cells" type="range" min="6" max="16" value="10">
    </div>
    <div class="mesh-slider">
      <label for="mesh-width">Band half-width</label><output for="mesh-width">0.50</output>
      <input id="mesh-width" type="range" min="0.30" max="0.80" step="0.05" value="0.50">
    </div>
    <div class="mesh-slider">
      <label for="mesh-slice">Visible depth along x</label><output for="mesh-slice">100%</output>
      <input id="mesh-slice" type="range" min="15" max="100" step="1" value="100">
    </div>
    <div class="mesh-display">
      <label class="mesh-switch"><input id="mesh-lines" type="checkbox" checked><span>Triangle edges</span></label>
      <button type="button" id="mesh-reset" disabled>Reset all</button>
    </div>
  </form>
  <div class="mesh-metrics" aria-live="polite" hidden>
    <div>Tetrahedra<strong id="mesh-tets"></strong></div>
    <div>Nodes<strong id="mesh-nodes"></strong></div>
    <div>Min. shape quality<strong id="mesh-quality"></strong></div>
    <div>Min. surface angle<strong id="mesh-angle"></strong></div>
  </div>
  <p class="mesh-status" role="status">Static preview. Enable JavaScript and WebGL to explore this mesh.</p>
</div>

<div class="experiment">
  <strong>Try an experiment</strong>
  <div>
    <button type="button" data-trial="grid">Refine the grid</button>
    <button type="button" data-trial="band">Thicken one side</button>
    <button type="button" data-trial="depth">Look inside</button>
  </div>
  <p id="trial-note" aria-live="polite">Drag the mesh to rotate it. The triangles trace the boundary of the solid. The tetrahedra fill its volume.</p>
</div>

The [band half-width](course-fields.md) sets a range of field values. Where the field changes quickly, the same range makes a thinner wall. **Shape quality** measures the worst tetrahedron in this mesh. A regular tetrahedron scores 1 and a flat one scores 0.

## Explore the algorithms

<div class="lesson-list">
  <a href="sampling/"><img src="assets/playground/sampling.svg" alt=""><span><small>01 &nbsp; Sampling</small><strong>Where did the hole go?</strong>Move the sample points and watch a small cavity disappear.</span></a>
  <a href="course-cutting/"><img src="assets/playground/cut.svg" alt=""><span><small>02 &nbsp; Cutting</small><strong>What stays inside a cut cell?</strong>Slide a plane through one tetrahedron and measure the remaining volume.</span></a>
  <a href="sweep/"><img src="assets/playground/sweep.svg" alt=""><span><small>03 &nbsp; CAD</small><strong>How round is a meshed tube?</strong>Change the layer count and measure the gap at the bore.</span></a>
</div>

## Choose the next question

- **Can I mesh this part?** Check [supported geometries and elements](roadmap.md), including STEP and IGES solids, particle packings and tagged surfaces.
- **Can I trust the result?** Inspect [element quality](quality.md) and see [how displacement changes with refinement](course-verification.md).
- **How do I reproduce it?** Find the [Python, Rust, C, C++ and browser interfaces](api/index.md).

<script type="module" src="assets/explorer.js"></script>
