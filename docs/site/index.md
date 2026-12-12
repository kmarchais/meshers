---
icon: lucide/orbit
title: Mesh explorer
hide:
  - navigation
  - toc
---

<div class="field-intro">
  <h1>From a field to a mesh</h1>
  <p>Choose a shape, change its thickness and see how many tetrahedra fill it.</p>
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
        <label><input type="radio" name="field" value="0" checked><span><img src="assets/fields/gyroid.webp" alt="">Gyroid</span></label>
        <label><input type="radio" name="field" value="1"><span><img src="assets/fields/schwarz-p.webp" alt="">Schwarz P</span></label>
        <label><input type="radio" name="field" value="2"><span><img src="assets/fields/diamond.webp" alt="">Diamond</span></label>
        <label><input type="radio" name="field" value="3"><span><img src="assets/fields/graded.webp" alt="">Graded</span></label>
        <label><input type="radio" name="field" value="4"><span><img src="assets/fields/i-wp.webp" alt="">I-WP</span></label>
        <label><input type="radio" name="field" value="5"><span><img src="assets/fields/wave.webp" alt="">Wave</span></label>
        <label><input type="radio" name="field" value="6"><span><img src="assets/fields/sphere.webp" alt="">Sphere</span></label>
        <label><input type="radio" name="field" value="7"><span><img src="assets/fields/tube.webp" alt="">Tube</span></label>
        <label><input type="radio" name="field" value="8"><span><img src="assets/fields/torus.webp" alt="">Torus</span></label>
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

[How thickness works](course-fields.md) · [Read the quality score](quality.md) · [Supported geometries](roadmap.md) · [API reference](api/index.md)

## Explore the algorithms

<div class="lesson-list">
  <a href="sampling/"><img src="assets/playground/sampling.svg" alt=""><span><small>01 &nbsp; Sampling</small><strong>Where did the hole go?</strong>Move the sample points and watch a small cavity disappear.</span></a>
  <a href="course-cutting/"><img src="assets/playground/cut.svg" alt=""><span><small>02 &nbsp; Cutting</small><strong>What stays inside a cut cell?</strong>Slide a plane through one tetrahedron and measure the remaining volume.</span></a>
  <a href="sweep/"><img src="assets/playground/sweep.svg" alt=""><span><small>03 &nbsp; CAD</small><strong>How round is a meshed tube?</strong>Change the layer count and measure the gap at the bore.</span></a>
</div>

<script type="module" src="assets/explorer.js"></script>
