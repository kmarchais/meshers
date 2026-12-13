import { fillSlider } from "./slider.js";

const lab = document.querySelector(".mesh-lab");
const form = lab.querySelector(".mesh-controls");
const stage = lab.querySelector(".mesh-stage");
const status = lab.querySelector(".mesh-status");
const reset = form.querySelector("#mesh-reset");
const lines = form.querySelector("#mesh-lines");
const cells = form.querySelector("#mesh-cells");
const width = form.querySelector("#mesh-width");
const slice = form.querySelector("#mesh-slice");
const field = form.elements.namedItem("field");
const spin = lab.querySelector("#mesh-spin");
const metrics = lab.querySelector(".mesh-metrics");
const note = document.querySelector("#trial-note");
const introduction = note.textContent;
const hints = [
  introduction,
  "Follow a passage to a box face. It continues in the neighboring cell.",
  "Rotate the diamond sheet to follow a branching passage.",
  "The gyroid thickens along x. Only the y and z faces still repeat.",
  "Look for the narrower passages where the walls nearly meet. Refine the grid to resolve them.",
  "View the wave edge-on. Its crests repeat in x and y.",
  "Reduce visible depth to see the hollow center. Both sides of the shell are teal.",
  "The orange rings close the ends of the tube. Compare them with the swept CAD tube below.",
  "Reduce visible depth to see the hollow tube inside the ring.",
];
status.textContent = "Loading the mesh…";
const trials = {
  grid: [0, 15, 0.5, 100, () => `At 10 cells per axis the gyroid needed ${starter.tets.toLocaleString()} tetrahedra. How many does it need at 15 with the same band width?`],
  band: [3, 10, 0.5, 100, hints[3]],
  depth: [0, 10, 0.5, 50, "Half the box is hidden. You see the backs of the boundary triangles through the opening. The mesh and its counts have not changed."],
};

function updateParameters() {
  for (const slider of [cells, width, slice]) fillSlider(slider);
  form.querySelector('output[for="mesh-cells"]').value = cells.value;
  form.querySelector('output[for="mesh-width"]').value = width.valueAsNumber.toFixed(2);
  form.querySelector('output[for="mesh-slice"]').value = slice.value + "%";
  viewer?.setSlice(slice.valueAsNumber / 100);
}

let viewer;
let loading = false;
let starter;
let inView = false;
let dirty = true;
let session = 0;
let worker;
let deadline;
let pending;

function cancelJob() {
  clearTimeout(pending);
  pending = undefined;
  clearTimeout(deadline);
  worker?.terminate();
  worker = undefined;
}

function show(data) {
  viewer.showMesh(data, lines.checked);
  lab.dataset.ready = "";
  viewer.setSlice(slice.valueAsNumber / 100);
  spin.disabled = reset.disabled = false;
  stage.querySelector("#mesh-name").textContent = form.querySelector('input[name="field"]:checked + span').textContent;
  stage.querySelector(".mesh-key span:last-child").hidden = data.wallCount === data.indices.length;
  lab.querySelector("#mesh-tets").textContent = data.tets.toLocaleString();
  lab.querySelector("#mesh-nodes").textContent = data.nodes.toLocaleString();
  lab.querySelector("#mesh-quality").textContent = data.minQuality.toFixed(3);
  lab.querySelector("#mesh-angle").textContent = data.minAngle.toFixed(1) + "°";
  metrics.hidden = false;
  status.textContent = "";
}

function fail(message) {
  cancelJob();
  status.textContent = message + (viewer ? " The previous mesh remains visible." : "");
}

function generate() {
  cancelJob();
  if (!viewer || !inView || document.hidden) return;
  dirty = false;
  if (field.value === "0" && cells.valueAsNumber === 10 && width.valueAsNumber === 0.5) {
    show(starter);
    return;
  }
  status.textContent = "Generating mesh…";
  try {
    const job = new Worker(new URL("./mesh-worker.js", import.meta.url), { type: "module" });
    worker = job;
    deadline = setTimeout(() => fail("The mesher took too long to load. Try again."), 45_000);
    job.onerror = () => { if (worker === job) fail("The mesher could not run. Try again."); };
    job.onmessage = ({ data }) => {
      if (worker !== job) return;
      if (data.ready) {
        clearTimeout(deadline);
        deadline = setTimeout(() => fail("Meshing timed out. Try fewer cells."), 5_000);
        return;
      }
      cancelJob(); // Drop the worker and its WebAssembly heap after every result.
      if (data.error) return fail("Mesh rejected. " + data.error);
      show(data);
    };
    job.postMessage({ field: Number(field.value), cells: cells.valueAsNumber, width: width.valueAsNumber });
  } catch {
    fail("The mesher could not start.");
  }
}

async function prepare() {
  if (!inView || document.hidden || loading) return;
  if (viewer) {
    if (dirty) generate();
    return;
  }
  const current = session;
  loading = true;
  try {
    const [module, data] = await Promise.all([
      import("./playground/viewer.js"),
      fetch(new URL("./playground/gyroid.json", import.meta.url)).then(response => {
        if (!response.ok) throw new Error("Initial mesh unavailable");
        return response.json();
      }),
    ]);
    if (current !== session || !inView || document.hidden) return;
    starter = { ...data, coords: new Float32Array(data.coords), indices: new Uint32Array(data.indices) };
    viewer = module.createViewer(stage);
    stage.querySelector("canvas").onpointerdown = () => setSpinning(false);
    generate();
  } catch {
    if (current === session) fail("The 3D view could not load. Showing the static gyroid.");
  } finally {
    if (current === session) loading = false;
  }
}

function setSpinning(active) {
  spin.setAttribute("aria-pressed", String(active));
  spin.textContent = active ? "Pause" : "Rotate";
  viewer?.setSpinning(active);
}
spin.onclick = () => setSpinning(spin.getAttribute("aria-pressed") !== "true");

function updateVisibility() {
  if (!inView || document.hidden) setSpinning(false);
  if (inView && !document.hidden) {
    prepare();
  } else if (worker || pending !== undefined) {
    cancelJob();
    dirty = true;
  }
}

form.addEventListener("input", ({ target }) => {
  note.textContent = hints[field.value];
  updateParameters();
  if (target === lines) return viewer?.setEdges(lines.checked);
  if (target === slice) return;
  dirty = true;
  cancelJob();
  if (inView && !document.hidden) pending = setTimeout(prepare, 220);
});

function setTrial([preset, resolution, band, depth, hint]) {
  if (stage.getBoundingClientRect().bottom < 100) lab.scrollIntoView({ block: "start" });
  setSpinning(false);
  field.value = String(preset);
  cells.value = resolution;
  width.value = band;
  slice.value = depth;
  lines.checked = true;
  viewer?.reset();
  updateParameters();
  note.textContent = typeof hint === "function" ? hint() : hint;
  dirty = true;
  cancelJob();
  prepare();
}
reset.onclick = () => setTrial([0, 10, 0.5, 100, introduction]);
for (const button of document.querySelectorAll("[data-trial]")) {
  button.onclick = () => setTrial(trials[button.dataset.trial]);
}
new IntersectionObserver(([entry]) => {
  inView = entry.isIntersecting;
  updateVisibility();
}).observe(lab);
document.addEventListener("visibilitychange", updateVisibility);
window.addEventListener("pagehide", () => {
  session++;
  cancelJob();
  viewer?.dispose();
  delete lab.dataset.ready;
  metrics.hidden = true;
  setSpinning(false);
  viewer = undefined;
  starter = undefined;
  loading = false;
  dirty = true;
  reset.disabled = spin.disabled = true;
});
window.addEventListener("pageshow", updateVisibility);
updateParameters();
