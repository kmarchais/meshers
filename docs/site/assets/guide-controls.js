import { fillSlider } from "./slider.js";
import { bandFigure, qualityFigure } from "./guide-figures.mjs";
import { cutFigure, foldFigure, sagFigure } from "./course-figures.mjs";
import { samplingFigure, swapFigure, sweepFigure } from "./experiments.mjs";

const figures = {
  swap: swapFigure, sampling: samplingFigure, sweep: sweepFigure, band: bandFigure,
  quality: qualityFigure, cut: cutFigure, sag: sagFigure, fold: foldFigure,
};
for (const figure of document.querySelectorAll("[data-guide]")) {
  const [input, second] = figure.querySelectorAll('input[type="range"]');
  const [output, detail] = figure.querySelectorAll("output");
  const diagram = figure.querySelector(".guide-diagram");
  function draw() {
    const result = figures[figure.dataset.guide](input.valueAsNumber, second?.valueAsNumber);
    diagram.innerHTML = result.graphic;
    output.value = result.value;
    fillSlider(input);
    if (second) {
      detail.value = result.detail;
      fillSlider(second);
    }
  }
  const play = document.createElement("button");
  play.type = "button";
  play.className = "guide-play";
  const name = input.labels[0].textContent.toLowerCase();
  let interval;
  function stop() {
    clearInterval(interval);
    interval = undefined;
    play.textContent = "Play";
    play.setAttribute("aria-label", "Animate " + name);
  }
  play.onclick = () => {
    if (interval !== undefined) return stop();
    play.textContent = "Pause";
    play.setAttribute("aria-label", "Pause " + name);
    if (input.valueAsNumber >= Number(input.max)) input.value = input.min;
    draw();
    const steps = (input.max - input.min) / Number(input.step || 1);
    interval = setInterval(() => {
      input.stepUp();
      draw();
      if (input.valueAsNumber >= Number(input.max)) stop();
    }, Math.max(50, 4500 / steps));
  };
  stop();
  figure.querySelector(".guide-control").append(play);
  figure.addEventListener("input", () => { stop(); draw(); });
  document.addEventListener("visibilitychange", () => { if (document.hidden) stop(); });
  draw();
  figure.dataset.ready = "";
}

const layers = document.querySelector("#cut-layers");
if (layers) {
  layers.addEventListener("change", (event) => {
    const image = layers.querySelector("img");
    const url = new URL(image.src);
    url.hash = event.target.value;
    image.src = url.href;
  });
  layers.dataset.ready = "";
}

const section = document.querySelector("#quality-section");
if (section) {
  import("./shape-range.js")
    .then(({ mountShapeRange }) => mountShapeRange(section))
    .catch(() => {
      section.querySelector('[role="status"]').textContent =
        "The interactive filter is unavailable. Showing the 46 cells up to 0.10.";
    });
}
