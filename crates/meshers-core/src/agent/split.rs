//! Explicit bisection of complete edge stars. Endpoints are external IDs.
//! Non-overlapping stars allow a batch to use the same incidence index.
use super::repair::Patch;
use super::*;
use crate::tet_adapt::bisect;

#[derive(Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Cylinder {
    pub tag: u32,
    pub origin: Point,
    pub axis: Point,
    pub radius: f64,
    pub tolerance: f64,
}

impl Cylinder {
    fn project(&self, x: Point) -> Result<Point> {
        let len = norm(self.axis);
        if len <= 0. || self.radius <= 0. || self.tolerance <= 0. {
            return Err("invalid cylindrical support".into());
        }
        let a = self.axis.map(|v| v / len);
        let offset = sub(x, self.origin);
        let axial = dot(offset, a);
        let radial: Point = std::array::from_fn(|k| offset[k] - axial * a[k]);
        let r = norm(radial);
        if r == 0. || !r.is_finite() {
            return Err("undefined cylinder projection".into());
        }
        Ok(std::array::from_fn(|k| {
            x[k] + radial[k] * (self.radius / r - 1.)
        }))
    }
}

type Edge = [usize; 2];
type Orbit = (BTreeMap<Edge, usize>, Vec<(usize, Edge, Edge)>);
fn edge(a: usize, b: usize) -> Edge {
    [a.min(b), a.max(b)]
}

impl Session {
    fn orbit(&self, edges: &[[u64; 2]]) -> Result<Orbit> {
        let mesh = &self.mesh;
        let mut orbit = BTreeMap::new();
        for &[a, b] in edges {
            let e = edge(lookup(&self.nodes, a)?, lookup(&self.nodes, b)?);
            if e[0] == e[1] {
                return Err("zero length edge".into());
            }
            orbit.insert(e, 0);
        }
        let mut links = vec![];
        for (axis, pairs) in mesh.pairs.iter().enumerate() {
            let map: HashMap<_, _> = pairs.iter().map(|&[a, b]| (a, b)).collect();
            let inverse: HashMap<_, _> = pairs.iter().map(|&[a, b]| (b, a)).collect();
            for e in orbit.keys().copied().collect::<Vec<_>>() {
                for (reverse, m) in [(false, &map), (true, &inverse)] {
                    if let (Some(&a), Some(&b)) = (m.get(&e[0]), m.get(&e[1])) {
                        let other = edge(a, b);
                        orbit.insert(other, 0);
                        let (lo, hi) = if reverse { (other, e) } else { (e, other) };
                        links.push((axis, lo, hi));
                    }
                }
            }
        }
        links.sort_unstable();
        links.dedup();
        for (i, v) in orbit.values_mut().enumerate() {
            *v = mesh.points.len() + i;
        }
        Ok((orbit, links))
    }

    pub(super) fn split(
        &mut self,
        edges: Vec<[u64; 2]>,
        max_cells: usize,
        coupled: bool,
    ) -> Result<Value> {
        if edges.is_empty() || edges.len() > 512 || max_cells > 100_000 {
            return Err("invalid edge or cell budget".into());
        }
        let m = &self.mesh;
        let (orbit, links) = self.orbit(&edges)?;
        if !coupled && !links.is_empty() {
            return Err("periodic edge requires coupled edit".into());
        }
        let mut surface = HashMap::<Edge, Vec<usize>>::new();
        for (k, &[a, b, c]) in m.faces.iter().enumerate() {
            for e in [edge(a, b), edge(a, c), edge(b, c)] {
                if orbit.contains_key(&e) {
                    surface.entry(e).or_default().push(k);
                }
            }
        }
        let mut p = Patch::default();
        let mut seen = HashSet::new();
        let mut projected = 0;
        let mut old_volume = 0.;
        let mut volume = 0.;
        let mut before = f64::INFINITY;
        let mut after = f64::INFINITY;
        for (&e, &mid) in &orbit {
            let [a, b] = e;
            if m.locked.contains(&a) || m.locked.contains(&b) {
                return Err("protected edge endpoint".into());
            }
            let [u, v] = e.map(|j| m.points[j]);
            let mut x = std::array::from_fn(|k| u[k] * 0.5 + v[k] * 0.5);
            if let Some(faces) = surface.get(&e) {
                if faces.len() != 2 {
                    return Err("nonmanifold surface edge".into());
                }
                let mut constraint: Option<&Cylinder> = None;
                for &k in faces {
                    if let Some(c) = m.cylinders.iter().find(|c| c.tag == m.tags[k]) {
                        if constraint.is_some_and(|s| s.tag != c.tag) {
                            return Err("intersecting cylinder supports".into());
                        }
                        constraint = Some(c);
                        for point in [u, v] {
                            if norm(sub(c.project(point)?, point)) > c.tolerance {
                                return Err("edge is off its CAD support".into());
                            }
                        }
                        x = c.project(x)?;
                    }
                }
                if constraint.is_some() {
                    projected += 1;
                }
                for &k in faces {
                    let [a, b, c] = m.faces[k].map(|i| m.points[i]);
                    let normal = cross(sub(b, a), sub(c, a));
                    if let Some(support) = constraint
                        && support.tag != m.tags[k]
                    {
                        if dot(normal, sub(x, a)).abs() > support.tolerance * norm(normal) {
                            return Err("projection would leave the adjoining cap".into());
                        }
                    }
                    p.split_faces.push((k, bisect(m.faces[k], e, mid)));
                }
            }
            p.added.push(x);
            let start = p.removed.len();
            let mut material = None;
            for &i in &self.stars[a] {
                let t = m.cells[i];
                if !t.contains(&b) {
                    continue;
                }
                if !seen.insert(i) {
                    return Err("overlapping stars, split in separate previews".into());
                }
                if x != std::array::from_fn(|k| u[k] * 0.5 + v[k] * 0.5)
                    && material.is_some_and(|mat| mat != m.materials[i])
                {
                    return Err("cannot project a material interface".into());
                }
                material = Some(m.materials[i]);
                if seen.len() * 2 > max_cells {
                    return Err("complete edge stars exceed patch budget".into());
                }
                p.removed.push(i);
                let xyz = t.map(|j| m.points[j]);
                old_volume += determinant(xyz) / 6.;
                before = before.min(quality(xyz));
                for child in bisect(t, e, mid) {
                    let xyz = child.map(|j| if j == mid { x } else { m.points[j] });
                    let v = determinant(xyz) / 6.;
                    if !v.is_finite() || v <= 0. {
                        return Err("projection inverts a child".into());
                    }
                    after = after.min(quality(xyz));
                    volume += v;
                    p.cells.push(child);
                    p.materials.push(m.materials[i]);
                }
            }
            if start == p.removed.len() {
                return Err("requested nodes do not form an edge".into());
            }
        }
        p.removed.sort_unstable();
        for (axis, lo, hi) in links {
            let shift = sub(m.points[m.pairs[axis][0][1]], m.points[m.pairs[axis][0][0]]);
            let offset = |e: Edge| orbit[&e] - m.points.len();
            let translation = sub(p.added[offset(hi)], p.added[offset(lo)]);
            if norm(sub(translation, shift))
                > 128. * f64::EPSILON * norm(shift).max(norm(p.added[offset(hi)]))
            {
                return Err("projected edge would break periodicity".into());
            }
            p.new_pairs.push((axis, [orbit[&lo], orbit[&hi]]));
        }
        let token = self.next_token()?;
        p.token = token;
        p.report = json!({
            "revision":self.mesh.revision,"proposal":token,"search":"split_complete_stars",
            "before":{"quality":before,"volume":old_volume,"cells":p.removed.len()},
            "after":{"quality":after,"volume":volume,"cells":p.cells.len(),"violations":0},
            "added_nodes":p.added.len(),"projected":projected,"new_pairs":p.new_pairs.len(),
            "solver_check":"requires fresh solve"
        });
        let result = p.report.clone();
        self.proposal = Some(p);
        Ok(result)
    }
}
