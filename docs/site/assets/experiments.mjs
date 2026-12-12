// The same constructions supply the interactive figures and the no-script posters.
const ink = "var(--paper,currentColor)";
const teal = "var(--mint,var(--teal))";
const orange = "var(--chart-copper,var(--copper))";
const stroke = "var(--track,var(--grid))";
const fmt = x => Number(x.toFixed(3));
const points = vertices => vertices.map(p => p.map(fmt).join(",")).join(" ");
const polygon = (vertices, fill, edge, attrs = "") =>
  `<polygon points="${points(vertices)}" fill="${fill}" stroke="${edge}" stroke-linejoin="round" ${attrs}/>`;
const text = (x, y, s, color = ink) =>
  `<text x="${x}" y="${y}" text-anchor="middle" style="fill:${color}">${s}</text>`;
const svg = (title, body) =>
  `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 640 290" role="img" aria-label="${title}"><title>${title}</title>${body}</svg>`;

// Clip each triangle against the negative half of the linearly interpolated field.
function clip(triangle) {
  const inside = [];
  triangle.forEach((p, i) => {
    const q = triangle[(i + 1) % 3];
    if (p[2] < 0) inside.push(p);
    if ((p[2] < 0) !== (q[2] < 0)) {
      const t = p[2] / (p[2] - q[2]);
      inside.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1]), 0]);
    }
  });
  return inside;
}

export function sampleHole(cells, offset) {
  const radius = 0.11;
  const polygons = [], samples = [];
  const node = (i, j) => {
    const x = (i + offset) / cells, y = (j + offset) / cells;
    return [x, y, (x - 0.5) ** 2 + (y - 0.5) ** 2 - radius ** 2];
  };
  let area = 0;
  for (let i = 0; i <= cells; ++i) {
    for (let j = 0; j <= cells; ++j) {
      const a = node(i, j);
      if (a[0] > 1 || a[1] > 1) continue;
      samples.push(a);
      const b = node(i + 1, j), c = node(i + 1, j + 1), d = node(i, j + 1);
      for (const tri of [[a, b, c], [a, c, d]]) {
        const part = clip(tri);
        if (!part.length) continue;
        polygons.push(part);
        part.forEach(([x, y], k) => {
          const [u, v] = part[(k + 1) % part.length];
          area += (x * v - y * u) / 2;
        });
      }
    }
  }
  return { radius, samples, polygons, area, fraction: area / (Math.PI * radius ** 2) };
}

export function samplingFigure(cells, shift = 50) {
  const { radius, samples, polygons, fraction } = sampleHole(cells, shift / 100);
  const hits = samples.filter(p => p[2] < 0).length;
  const summary = hits ? `${hits} inside · ${(100 * fraction).toFixed(1)}% of area` : "No samples inside · hole lost";
  const screen = ([x, y]) => [350 + x * 228, 22 + y * 228];
  const grid = x => `<rect x="${x}" y="22" width="228" height="228" fill="${teal}" fill-opacity=".08" stroke="${stroke}"/>`;
  const hole = (cx, attrs) => `<circle cx="${cx}" cy="136" r="${228 * radius}" ${attrs}/>`;
  const dots = samples.map(p => {
    const [x,y] = screen(p);
    return `<circle cx="${fmt(x)}" cy="${fmt(y)}" r="${p[2] < 0 ? 3.2 : 1.8}" fill="${p[2] < 0 ? orange : ink}" opacity=".82"/>`;
  });
  const result = polygons.map(poly => polygon(poly.map(screen), "#33b6a0", ink, 'stroke-width=".7"'));
  return {
    graphic: svg("Exact circular hole and its reconstruction from samples. " + summary,
      grid(62) + hole(176, `fill="#33b6a0" stroke="${teal}"`) +
      text(176, 274, "Exact hole · radius 0.11") +
      grid(350) + result.join("") + hole(464, `fill="none" stroke="${orange}" stroke-dasharray="4 3" stroke-width="2"`) +
      dots.join("") + text(464, 274, summary, orange)),
    value: cells + " × " + cells,
    detail: shift + "% of a cell",
  };
}

export function sweepFigure(sectors, layers = 3) {
  // Orthographic projection along negative y from above. Draw only visible faces.
  const theta = 2 * Math.PI / sectors;
  const sag = 3 * (1 - Math.cos(theta / 2));
  const ring = (radius, i, z) => {
    const a = theta * i;
    return [166 + 25 * radius * Math.cos(a), 173 + 12 * radius * Math.sin(a) - 23 * z];
  };
  const inner = [], outer = [], top = [], arcs = [];
  const height = 4;
  for (let i = 0; i < sectors; ++i) {
    const near = Math.sin(theta * (i + 0.5)) > 0;
    for (const r of [3, 5]) {
      if ((r === 5) !== near) continue;
      const shade = Math.round(41 + 13 * Math.cos(theta * (i + 0.5) + 1.7));
      for (let j = 0; j < layers; ++j) {
        const z = height * j / layers, next = height * (j + 1) / layers;
        (r === 3 ? inner : outer).push(polygon([ring(r,i,z), ring(r,i+1,z), ring(r,i+1,next), ring(r,i,next)],
          r === 5 ? `hsl(173 52% ${shade}%)` : `hsl(26 80% ${shade+9}%)`, "#103f49"));
      }
    }
    for (const r of [3, 4]) {
      top.push(polygon([ring(r,i,height), ring(r+1,i,height), ring(r+1,i+1,height), ring(r,i+1,height)], "#77dbc4", "#164755"));
    }
    const a = (i - 0.5) * theta;
    arcs.push([479 + 107 * Math.sin(a), 132 - 107 * Math.cos(a)]);
  }
  const y = 132 - 107 * Math.cos(theta / 2);
  const count = `${sectors * 2 * layers} hexahedra`;
  const gap = "Max. gap " + sag.toFixed(3) + " mm";
  return {
    graphic: svg(`Tube with ${count}. Bore section. ${gap}`,
      inner.join("") + outer.join("") + top.join("") + text(166, 274, count) +
      `<circle cx="479" cy="132" r="107" fill="${orange}" fill-opacity=".16" stroke="${orange}" stroke-width="2"/>` +
      polygon(arcs, "var(--lab-panel, var(--wash))", teal, 'stroke-width="2"') +
      `<path d="M479 25V${y}" stroke="${orange}" stroke-width="4"/>` +
      text(479, 127, "Bore radius") + text(479, 149, "3 mm") +
      text(479, 274, gap, orange)),
    value: String(sectors), detail: String(layers), sag,
  };
}

// Two congruent pyramids share a unit-circumradius equilateral base.
// Gamma = sqrt(24) * inradius / longest edge, with inradius = 3V / surface area.
export function swapFigure(percent) {
  const h = percent / 100;
  const base = 3 * Math.sqrt(3) / 4;
  const side = Math.sqrt(3) * Math.hypot(0.5, h) / 2;
  const before = Math.sqrt(24) * base * h / ((base + 3 * side) * Math.sqrt(3));
  const after = Math.sqrt(24) * (2 * base * h / 3) / ((2 * side + 2 * h) * Math.max(Math.sqrt(3), 2 * h));
  function patch(cx, swapped) {
    const rim = [0, 1, 2].map(i => {
      const a = i * 2 * Math.PI / 3 + 0.26;
      return [cx + 115 * Math.cos(a), 128 + 21 * Math.sin(a)];
    });
    const tips = [[cx, 128 - h * 113], [cx, 128 + h * 113]];
    const cells = rim.map((p,i) => {
      const q = rim[(i+1)%3];
      return tips.map(t => polygon([t,p,q], teal, teal, 'fill-opacity=".10" stroke-opacity=".7"')).join("");
    }).join("");
    const feature = swapped
      ? `<path d="M${cx} ${fmt(tips[0][1])}V${fmt(tips[1][1])}" stroke="${orange}" stroke-width="5"/>`
      : polygon(rim, orange, orange, 'fill-opacity=".42" stroke-width="2"');
    return cells + feature + [...rim,...tips].map(([x,y]) =>
      `<circle cx="${fmt(x)}" cy="${fmt(y)}" r="4" fill="${ink}"/>`).join("");
  }
  const left = "2 cells · γ " + before.toFixed(3);
  const right = "3 cells · γ " + after.toFixed(3);
  return {
    graphic: svg(`Replace a shared face with an edge. ${left}. ${right}.`,
      patch(150,false) + patch(475,true) +
      text(150,265,left) + text(475,265,right) +
      `<path d="M298 128h40l-9 -9m9 9-9 9" fill="none" stroke="${ink}" stroke-width="2"/>`),
    value: h.toFixed(2), before, after,
  };
}
