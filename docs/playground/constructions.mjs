// Small vector studies for the capability guides. All dimensions are schematic.
const edge = "#174455";
const mint = "#77dbc4";
const copper = "#ffa057";
const point = p => p.map(n => +n.toFixed(2)).join(",");
const face = (ps, color) =>
  `<polygon points="${ps.map(point).join(" ")}" fill="${color}" stroke="${edge}" stroke-linejoin="round"/>`;
const range = n => Array.from({ length: n }, (_, i) => i);

export function prism() {
  const corner = (x, y, z) => [120 + x * 32 - y * 22, 117 + x * 13 + y * 15 - z * 35];
  let cells = "";
  for (const z of range(2)) {
    for (const i of [-2, -1, 0, 1]) {
      const wall = (u, h) => corner(u, 1, h);
      cells += face([wall(i,z), wall(i+1,z), wall(i+1,z+1), wall(i,z+1)], "#39ac9c");
    }
    for (const i of [-1, 0]) {
      const wall = (u, h) => corner(2, u, h);
      cells += face([wall(i,z), wall(i+1,z), wall(i+1,z+1), wall(i,z+1)], "#208678");
    }
  }
  for (const x of [-2, -1, 0, 1]) {
    for (const y of [-1, 0]) {
      const a = corner(x,y,2), b = corner(x+1,y+1,2);
      cells += face([a,corner(x+1,y,2),b], copper) + face([a,corner(x,y+1,2),b], copper);
    }
  }
  return cells;
}

// A ring torus is swept around a vertical axis. Sort visible patches back to front.
export function revolution() {
  const cells = [];
  function vertex(i, j) {
    const t = i * Math.PI / 12, a = j * Math.PI / 6;
    const r = 69 + 29 * Math.cos(a);
    const y = r * Math.sin(t), z = 29 * Math.sin(a);
    return [120 + r * Math.cos(t), 86 + 0.6*y - 0.8*z, 0.8*y + 0.6*z];
  }
  for (const i of range(24)) {
    for (const j of range(12)) {
      const quad = [vertex(i,j), vertex(i+1,j), vertex(i+1,j+1), vertex(i,j+1)];
      const a = (j + 0.5) * Math.PI / 6;
      const light = 48 + 16 * Math.sin(a) - 7 * Math.cos(i * Math.PI / 12);
      const color = i === 6 ? copper : `hsl(173 54% ${light}%)`;
      cells.push({ depth: quad.reduce((s,p) => s+p[2],0), svg: face(quad.map(p=>p.slice(0,2)), color) });
    }
  }
  return cells.sort((a,b) => a.depth - b.depth).map(c=>c.svg).join("");
}

export function tube() {
  const rim = (i, r, z) => [120 + r*Math.cos(i*Math.PI/8), 128 + r*0.49*Math.sin(i*Math.PI/8) - z*21];
  let cells = "";
  for (const r of [43, 82]) {
    for (const k of range(8)) {
      const i = r === 43 ? k+8 : k;
      const color = r === 43 ? copper : `hsl(173 55% ${52 - k*2.7}%)`;
      for (const z of range(4)) {
        cells += face([rim(i,r,z),rim(i+1,r,z),rim(i+1,r,z+1),rim(i,r,z+1)],color);
      }
    }
  }
  for (const i of range(16)) {
    cells += face([rim(i,43,4),rim(i+1,43,4),rim(i+1,82,4),rim(i,82,4)],mint);
  }
  return cells;
}

// Section through the three equal spheres used in the C example.
export function particles(mode) {
  const centers = [68, 120, 172];
  const disks = centers.map(x => `<circle cx="${x}" cy="86" r="52"/>`).join("");
  const box = '<rect x="4" y="12" width="232" height="148" rx="8"/>';
  const seams = '<path d="M94 41V131M146 41V131" stroke="#174455" stroke-width="2"/>';
  return `<defs><clipPath id="union">${disks}</clipPath></defs>
    <g fill="${mode === "pores" ? mint : "var(--wash)"}" stroke="var(--grid)">${box}</g>
    <g stroke="var(--teal)" stroke-width="3" fill="none">${disks}</g>
    <g fill="${mode === "pores" ? "var(--wash)" : mint}">${disks}</g>` +
    (mode === "regions" ? `<g clip-path="url(#union)"><rect x="94" y="34" width="52" height="104" fill="${copper}"/>
      <rect x="146" y="34" width="80" height="104" fill="#87c7ea"/>${seams}</g>` +
      centers.map((x,i) => `<text x="${x}" y="91" text-anchor="middle" style="fill:#163243;font-weight:bold">${i+1}</text>`).join("") : "");
}
