//! Revision-bound inspection of conforming linear tetrahedra.
//! Connectivity uses dense offsets. Selections and results use external IDs.
use crate::{
    Point, Tet, cavity, cross, determinant, dot, face_key, face_parity, min_dihedral, norm,
    quality, sub, tet_faces,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

type Face = [usize; 3];
mod repair;
mod split;
pub use repair::{Objective, Repair};
pub use split::Cylinder;
#[cfg(test)]
mod tests;
type Result<T> = std::result::Result<T, String>;

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Bundle {
    pub version: u32,
    pub revision: u64,
    pub length_unit: String,
    pub points: Vec<Point>,
    pub cells: Vec<Tet>,
    #[serde(default)]
    pub node_ids: Vec<u64>,
    #[serde(default)]
    pub cell_ids: Vec<u64>,
    #[serde(default)]
    pub materials: Vec<u32>,
    #[serde(default)]
    pub faces: Vec<Face>,
    #[serde(default)]
    pub tags: Vec<u32>,
    #[serde(default)]
    pub names: BTreeMap<String, u32>,
    #[serde(default)]
    pub pairs: Vec<Vec<[usize; 2]>>,
    #[serde(default)]
    pub locked: Vec<usize>,
    #[serde(default)]
    pub cylinders: Vec<Cylinder>,
    #[serde(default)]
    pub selection: Vec<u64>,
    #[serde(default)]
    pub analysis: Option<Analysis>,
    #[serde(default)]
    pub fields: BTreeMap<String, Field>,
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Analysis {
    pub revision: u64,
    pub load_case: String,
    pub step: String,
    pub precision: String,
    pub converged: bool,
    pub stress_unit: String,
    pub frame: String,
    pub stress_location: String,
    #[serde(default)]
    pub stress: Vec<(u64, [Point; 3])>,
    #[serde(default)]
    pub displacement: Vec<(u64, Point)>,
    #[serde(default)]
    pub free_tags: Vec<u32>,
    // Applied forces and reactions in the model frame, by node ID.
    #[serde(default)]
    pub forces: Vec<(u64, Point)>,
    #[serde(default)]
    pub force_unit: Option<String>,
}

#[derive(Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Field {
    pub unit: String,
    pub values: Vec<Option<f64>>,
}

#[derive(Deserialize, Default)]
#[serde(default, deny_unknown_fields)]
pub struct Region {
    pub ids: Option<Vec<u64>>,
    pub node: Option<u64>,
    pub bounds: Option<[Point; 2]>,
    pub tag: Option<u32>,
    pub material: Option<u32>,
    pub handle: Option<String>,
    pub picked: bool,
    pub rings: usize,
}

#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Metric {
    Quality,
    Dihedral,
    Gamma,
    Size,
    SizeRatio,
    Traction,
    Displacement,
    Field(String),
    NeighborMax(Box<Metric>),
    Ratio([Box<Metric>; 2]),
}

#[derive(Deserialize)]
#[serde(tag = "op", rename_all = "snake_case", deny_unknown_fields)]
pub enum Request {
    Resolution {
        #[serde(default)]
        region: Region,
        edge_limit: f64,
        min_volume_fraction: f64,
    },
    Snapshot,
    Interfaces,
    Split {
        edges: Vec<[u64; 2]>,
        max_cells: usize,
        #[serde(default)]
        coupled: bool,
    },
    Repair {
        options: Repair,
    },
    Compare {
        proposal: u64,
    },
    Patch {
        proposal: u64,
    },
    Candidate {
        proposal: u64,
    },
    Apply {
        proposal: u64,
        #[serde(default)]
        accept_partial: bool,
    },
    Undo,
    /// Full arrays for local visualization. Never exposed as an MCP tool.
    Values {
        metric: Metric,
    },
    FaceTraction,
    Inspect {
        #[serde(default)]
        region: Region,
    },
    Evaluate {
        metric: Metric,
        #[serde(default)]
        region: Region,
        #[serde(default)]
        offset: usize,
    },
    Find {
        metric: Metric,
        #[serde(default)]
        region: Region,
        range: [Option<f64>; 2],
        below: Option<f64>,
        #[serde(default)]
        offset: usize,
    },
}

pub struct Session {
    mesh: Bundle,
    nodes: HashMap<u64, usize>,
    ids: HashMap<u64, usize>,
    stars: Vec<Vec<usize>>,
    neighbors: Vec<Vec<usize>>,
    owners: Vec<usize>,
    exterior: HashMap<usize, Vec<usize>>,
    fields: BTreeMap<String, Field>,
    weights: Vec<f64>,
    face_traction: Vec<Option<f64>>,
    groups: Vec<Vec<usize>>,
    query: u64,
    proposal: Option<repair::Patch>,
    previous: Option<Bundle>,
    serial: u64,
}

fn index(ids: &mut Vec<u64>, len: usize) -> Result<HashMap<u64, usize>> {
    if ids.is_empty() {
        ids.extend(0..len as u64);
    }
    let map: HashMap<_, _> = ids.iter().copied().zip(0..).collect();
    if ids.len() != len || map.len() != len {
        return Err("duplicate or misaligned external IDs".into());
    }
    Ok(map)
}

fn lookup(map: &HashMap<u64, usize>, id: u64) -> Result<usize> {
    map.get(&id)
        .copied()
        .ok_or_else(|| format!("unknown entity ID {id}"))
}

impl Session {
    pub fn from_json(input: &str) -> Result<Self> {
        Self::new(serde_json::from_str(input).map_err(|e| e.to_string())?)
    }

    pub fn call(&mut self, revision: u64, input: &str) -> Result<String> {
        let command = serde_json::from_str(input).map_err(|e| e.to_string())?;
        self.execute(revision, command).map(|v| v.to_string())
    }

    pub fn new(mut mesh: Bundle) -> Result<Self> {
        let n = mesh.cells.len();
        let m = mesh.points.len();
        if mesh.version != 1
            || mesh.length_unit.is_empty()
            || n == 0
            || mesh.points.iter().flatten().any(|x| !x.is_finite())
            || mesh.locked.iter().any(|&v| v >= m)
        {
            return Err(
                "expected version 1, finite coordinates, length units and a nonempty Tet4 mesh"
                    .into(),
            );
        }
        let nodes = index(&mut mesh.node_ids, m)?;
        let ids = index(&mut mesh.cell_ids, n)?;
        for &id in &mesh.selection {
            lookup(&ids, id)?;
        }
        if mesh.materials.is_empty() {
            mesh.materials.resize(n, 0);
        }
        if mesh.materials.len() != n
            || mesh.fields.values().any(|f| {
                f.values.len() != n
                    || f.unit.is_empty()
                    || f.values.iter().flatten().any(|x| !x.is_finite())
            })
        {
            return Err("invalid material or field array".into());
        }
        let mut stars = vec![vec![]; m];
        let mut neighbors = vec![vec![]; n];
        let mut facets = HashMap::new();
        let mut link = |i: usize, j: usize| {
            neighbors[i].push(j);
            neighbors[j].push(i);
        };
        for (i, t) in mesh.cells.iter().enumerate() {
            for &v in t {
                stars.get_mut(v).ok_or("invalid node offset")?.push(i);
            }
            let det = determinant(t.map(|v| mesh.points[v]));
            if !det.is_finite() || det <= 0. {
                return Err(format!("invalid orientation at cell {}", mesh.cell_ids[i]));
            }
            for f in tet_faces(t) {
                let key = face_key(f);
                if let Some(previous) = facets.insert(key, Some((i, f))) {
                    let Some((j, g)) = previous else {
                        return Err("nonmanifold face".into());
                    };
                    if face_parity(g) == face_parity(f) {
                        return Err("inconsistent face orientation".into());
                    }
                    link(i, j);
                    facets.insert(key, None);
                }
            }
        }
        let mut skin: BTreeMap<_, _> = facets
            .into_iter()
            .filter_map(|(k, f)| f.map(|v| (k, v)))
            .collect();
        if mesh.faces.is_empty() {
            mesh.faces = skin.values().map(|&(_, f)| f).collect();
        }
        if mesh.tags.is_empty() {
            mesh.tags.resize(mesh.faces.len(), 0);
        }
        if mesh.tags.len() != mesh.faces.len() || skin.len() != mesh.faces.len() {
            return Err("expected complete tagged exterior".into());
        }
        if mesh.pairs.len() > 3 {
            return Err("at most three periodic axes".into());
        }
        let mut cylinder_tags = HashSet::new();
        for c in &mesh.cylinders {
            if !mesh.tags.contains(&c.tag)
                || !cylinder_tags.insert(c.tag)
                || norm(c.axis) == 0.
                || c.tolerance <= 0.
                || c.radius <= 0.
            {
                return Err("invalid or duplicate cylindrical face support".into());
            }
        }
        for pairs in &mesh.pairs {
            let map: HashMap<_, _> = pairs.iter().map(|&[a, b]| (a, b)).collect();
            if pairs.iter().any(|&[a, b]| a >= m || b >= m || a == b)
                || map.len() != pairs.len()
                || map.values().collect::<HashSet<_>>().len() != pairs.len()
            {
                return Err("invalid periodic pairing".into());
            }
            if map.is_empty() {
                continue;
            }
            let [a, b] = pairs[0];
            let shift = sub(mesh.points[b], mesh.points[a]);
            for &[u, v] in pairs {
                let delta = sub(mesh.points[v], mesh.points[u]);
                let scale = norm(mesh.points[u])
                    .max(norm(mesh.points[v]))
                    .max(norm(shift));
                if norm(sub(delta, shift)) > 128. * f64::EPSILON * scale {
                    return Err("expected matching translational periodic pairs".into());
                }
            }
            let high: HashSet<_> = map.values().copied().collect();
            let mut matching = 0;
            let mut opposite = 0;
            for (&f, &(i, _)) in &skin {
                opposite += usize::from(f.iter().all(|v| high.contains(v)));
                if f.iter().all(|v| map.contains_key(v)) {
                    let g = face_key(f.map(|v| map[&v]));
                    let &(j, _) = skin.get(&g).ok_or("missing periodic face")?;
                    link(i, j);
                    matching += 1;
                }
            }
            if matching != opposite {
                return Err("unmatched high periodic face".into());
            }
        }
        let mut owners = Vec::new();
        let mut exterior = HashMap::<usize, Vec<usize>>::new();
        for &f in &mesh.faces {
            let (i, g) = skin
                .remove(&face_key(f))
                .ok_or("unknown or duplicate exterior face")?;
            if face_parity(f) != face_parity(g) {
                return Err("inward exterior face".into());
            }
            exterior.entry(i).or_default().push(owners.len());
            owners.push(i);
        }
        let mut session = Self {
            mesh,
            nodes,
            ids,
            stars,
            neighbors,
            owners,
            exterior,
            fields: BTreeMap::new(),
            weights: vec![0.; n],
            face_traction: vec![],
            groups: vec![],
            query: 0,
            proposal: None,
            previous: None,
            serial: 0,
        };
        session.load_results()?;
        Ok(session)
    }

    fn load_results(&mut self) -> Result<()> {
        let mesh = &self.mesh;
        let Some(r) = &mesh.analysis else {
            return Ok(());
        };
        if r.revision != mesh.revision
            || r.frame != "global"
            || r.load_case.is_empty()
            || r.step.is_empty()
            || !matches!(r.precision.as_str(), "float32" | "float64")
        {
            return Err("stale result or missing case, step, global frame or precision".into());
        }
        if !r.stress.is_empty() && (r.stress_location != "raw_cell" || r.stress_unit.is_empty()) {
            return Err("traction requires raw cell tensors with stress units".into());
        }
        if !r.forces.is_empty() && r.force_unit.as_ref().is_none_or(String::is_empty) {
            return Err("missing force unit".into());
        }
        if r.free_tags.iter().any(|tag| !mesh.tags.contains(tag)) {
            return Err("unknown traction-free face tag".into());
        }
        for &(id, _) in &r.forces {
            lookup(&self.nodes, id)?;
        }
        let mut stress = vec![None; mesh.cells.len()];
        for &(id, tensor) in &r.stress {
            if stress[lookup(&self.ids, id)?].replace(tensor).is_some() {
                return Err("duplicate cell stress".into());
            }
        }
        let mut u = vec![None; mesh.points.len()];
        for &(id, d) in &r.displacement {
            if u[lookup(&self.nodes, id)?].replace(norm(d)).is_some() {
                return Err("duplicate nodal result".into());
            }
        }
        let values = mesh
            .cells
            .iter()
            .map(|t| t.iter().try_fold(0_f64, |x, &v| Some(x.max(u[v]?))))
            .collect();
        self.fields.insert(
            "displacement".into(),
            Field {
                unit: mesh.length_unit.clone(),
                values,
            },
        );
        let mut sum = vec![0.; mesh.cells.len()];
        self.face_traction.resize(mesh.faces.len(), None);
        for (k, &i) in self.owners.iter().enumerate() {
            let Some(sigma) = stress[i] else { continue };
            if !r.free_tags.contains(&mesh.tags[k]) {
                continue;
            }
            let [a, b, c] = mesh.faces[k].map(|v| mesh.points[v]);
            let normal = cross(sub(b, a), sub(c, a));
            let area = norm(normal) / 2.;
            let traction = sigma.map(|row| dot(row, normal) / (2. * area));
            self.face_traction[k] = Some(norm(traction));
            sum[i] += area * dot(traction, traction);
            self.weights[i] += area;
        }
        let values = sum
            .iter()
            .zip(&self.weights)
            .map(|(s, &w)| (w > 0.).then(|| (s / w).sqrt()))
            .collect();
        self.fields.insert(
            "traction".into(),
            Field {
                unit: r.stress_unit.clone(),
                values,
            },
        );
        Ok(())
    }

    fn select(&self, region: &Region) -> Result<Vec<usize>> {
        let mut chosen = if let Some(h) = &region.handle {
            let prefix = format!("{}:{}:", self.mesh.revision, self.query);
            h.strip_prefix(&prefix)
                .and_then(|i| i.parse::<usize>().ok())
                .and_then(|i| self.groups.get(i))
                .ok_or("stale region handle")?
                .clone()
        } else if let Some(ids) = &region.ids {
            ids.iter()
                .map(|&id| lookup(&self.ids, id))
                .collect::<Result<_>>()?
        } else if region.picked {
            self.mesh
                .selection
                .iter()
                .map(|&id| lookup(&self.ids, id))
                .collect::<Result<_>>()?
        } else if let Some(id) = region.node {
            self.stars[lookup(&self.nodes, id)?].clone()
        } else {
            (0..self.mesh.cells.len()).collect()
        };
        if [
            region.handle.is_some(),
            region.ids.is_some(),
            region.picked,
            region.node.is_some(),
        ]
        .into_iter()
        .filter(|x| *x)
        .count()
            > 1
        {
            return Err("choose one selection source".into());
        }
        if let Some(tag) = region.tag {
            chosen.retain(|i| {
                self.exterior
                    .get(i)
                    .is_some_and(|faces| faces.iter().any(|&k| self.mesh.tags[k] == tag))
            });
        }
        if let Some(mat) = region.material {
            chosen.retain(|&i| self.mesh.materials[i] == mat);
        }
        if let Some([lo, hi]) = region.bounds {
            chosen.retain(|&i| {
                let p = self.mesh.cells[i].map(|v| self.mesh.points[v]);
                (0..3)
                    .all(|a| (lo[a]..=hi[a]).contains(&(p.iter().map(|q| q[a]).sum::<f64>() / 4.)))
            });
        }
        chosen.sort_unstable();
        chosen.dedup();
        let mut seen: HashSet<_> = chosen.iter().copied().collect();
        let mut start = 0;
        for _ in 0..region.rings {
            let end = chosen.len();
            if end == start {
                break;
            }
            for k in start..end {
                for &j in &self.neighbors[chosen[k]] {
                    if seen.insert(j) {
                        chosen.push(j)
                    }
                }
            }
            start = end;
        }
        Ok(chosen)
    }

    fn unit(&self, m: &Metric, depth: u8) -> Result<String> {
        if depth > 4 {
            return Err("metric nesting limit exceeded".into());
        }
        match m {
            Metric::Field(k) => self
                .mesh
                .fields
                .get(k)
                .map(|f| f.unit.clone())
                .ok_or("unknown host field".into()),
            Metric::Traction | Metric::Displacement => {
                let r = self.mesh.analysis.as_ref().ok_or("no analysis attached")?;
                if !r.converged {
                    return Err("unconverged solve".into());
                }
                if matches!(m, Metric::Traction) {
                    if r.stress.is_empty() || r.free_tags.is_empty() {
                        return Err("need raw stresses and traction-free tags".into());
                    }
                    Ok(r.stress_unit.clone())
                } else {
                    Ok(self.mesh.length_unit.clone())
                }
            }
            Metric::Dihedral => Ok("deg".into()),
            Metric::Size => Ok(self.mesh.length_unit.clone()),
            Metric::NeighborMax(inner) => self.unit(inner, depth + 1),
            Metric::Ratio([a, b]) => {
                if self.unit(a, depth + 1)? != self.unit(b, depth + 1)? {
                    return Err("ratio requires matching units".into());
                }
                Ok("1".into())
            }
            _ => Ok("1".into()),
        }
    }

    fn sample(&self, i: usize, m: &Metric) -> Option<f64> {
        let p = || self.mesh.cells[i].map(|v| self.mesh.points[v]);
        let x = match m {
            Metric::Field(k) => self.mesh.fields.get(k)?.values[i]?,
            Metric::Traction => self.fields.get("traction")?.values[i]?,
            Metric::Displacement => self.fields.get("displacement")?.values[i]?,
            Metric::Gamma => cavity::gamma(p()),
            Metric::Quality => quality(p()),
            Metric::Dihedral => min_dihedral(p()),
            Metric::Size => (determinant(p()) / 6.).cbrt(),
            Metric::SizeRatio => {
                let h = self.sample(i, &Metric::Size)?;
                self.neighbors[i].iter().try_fold(1_f64, |acc, &j| {
                    let k = self.sample(j, &Metric::Size)?;
                    Some(acc.max(h / k).max(k / h))
                })?
            }
            Metric::NeighborMax(inner) => self.neighbors[i]
                .iter()
                .map(|&j| self.sample(j, inner))
                .collect::<Option<Vec<_>>>()?
                .into_iter()
                .reduce(f64::max)?,
            Metric::Ratio([a, b]) => self.sample(i, a)? / self.sample(i, b)?,
        };
        x.is_finite().then_some(x)
    }

    fn summary(&self, cells: &[usize], metric: &Metric, offset: usize) -> Result<Value> {
        let unit = self.unit(metric, 0)?;
        let mut values: Vec<_> = cells
            .iter()
            .filter_map(|&i| Some((self.sample(i, metric)?, i)))
            .collect();
        values.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut sum = 0.;
        let mut weight = 0.;
        for &(x, i) in &values {
            let w = if matches!(metric, Metric::Traction) {
                self.weights[i]
            } else {
                1.
            };
            weight += w;
            sum += w * x * x;
        }
        let page: Vec<_> = values
            .iter()
            .skip(offset)
            .take(16)
            .map(|&(x, i)| (self.mesh.cell_ids[i], x))
            .collect();
        let at = |q: usize| {
            values
                .get(values.len().saturating_sub(1) * q / 100)
                .map(|v| v.0)
        };
        Ok(json!({
            "unit": unit, "selected": cells.len(), "covered": values.len(),
            "min": at(0), "p05": at(5), "median": at(50), "max": at(100),
            "rms": (weight>0.).then(|| (sum/weight).sqrt()), "weight": weight,
            "samples": page, "max_id": values.last().map(|p|self.mesh.cell_ids[p.1])
        }))
    }

    fn resolution(&self, chosen: &[usize], limit: f64, fraction: f64) -> Result<Value> {
        if !limit.is_finite() || limit <= 0. || !(0. ..=1.).contains(&fraction) {
            return Err("expected positive edge limit and volume fraction in [0,1]".into());
        }
        let mut selected = vec![false; self.mesh.cells.len()];
        for &i in chosen {
            selected[i] = true;
        }
        let mut total = [0.; 2];
        let mut covered = [0.; 2];
        let mut counts = [0_usize; 2];
        let mut longest = [0_f64; 2];
        for (i, cell) in self.mesh.cells.iter().enumerate() {
            let side = usize::from(!selected[i]);
            let p = cell.map(|v| self.mesh.points[v]);
            let six_volume = determinant(p);
            let length = (1..4)
                .flat_map(|j| (0..j).map(move |k| norm(sub(p[j], p[k]))))
                .fold(0., f64::max);
            total[side] += six_volume;
            if !length.is_finite() || !total[side].is_finite() || six_volume <= 0. {
                return Err("invalid Tet4 measures".into());
            }
            longest[side] = longest[side].max(length);
            if length <= limit {
                covered[side] += six_volume;
                counts[side] += 1;
            }
        }
        let summary = |side: usize, cells: usize| {
            json!({"cells":cells,"volume":total[side] / 6.,"covered_cells":counts[side],
                "max_edge":(cells>0).then_some(longest[side]),
                "volume_fraction":(cells>0).then(|| covered[side]/total[side])})
        };
        Ok(json!({
            "revision": self.mesh.revision, "length_unit":self.mesh.length_unit,
            "edge_limit":limit, "min_volume_fraction":fraction,
            "inside": summary(0, chosen.len()),
            "outside":summary(1, selected.len()-chosen.len()),
            "passed": !chosen.is_empty() && (counts[0] == chosen.len()
                || (fraction < 1. && covered[0]/total[0] >= fraction))
        }))
    }

    fn inspect(&self, chosen: &[usize]) -> Result<Value> {
        let mesh = &self.mesh;
        let inside: HashSet<_> = chosen.iter().copied().collect();
        let outside: BTreeSet<_> = chosen
            .iter()
            .flat_map(|&i| &self.neighbors[i])
            .copied()
            .filter(|j| !inside.contains(j))
            .collect();
        let tags: BTreeSet<_> = chosen
            .iter()
            .filter_map(|i| self.exterior.get(i))
            .flatten()
            .map(|&k| mesh.tags[k])
            .collect();
        let materials: BTreeSet<_> = chosen.iter().map(|&i| mesh.materials[i]).collect();
        let connectivity: Vec<_> = chosen
            .iter()
            .take(16)
            .map(|&i| (mesh.cell_ids[i], mesh.cells[i].map(|v| mesh.node_ids[v])))
            .collect();
        let analysis = mesh.analysis.as_ref().map(|r| {
            let mut force = [0.; 3];
            let mut moment = [0.; 3];
            for &(id, f) in &r.forces {
                let torque = cross(mesh.points[self.nodes[&id]], f);
                for a in 0..3 {
                    force[a] += f[a];
                    moment[a] += torque[a];
                }
            }
            json!({
                "load_case": r.load_case, "step": r.step, "converged": r.converged,
                "precision": r.precision, "stress_location": r.stress_location,
                "stress_cells": r.stress.len(), "free_tags": r.free_tags,
                "balance": (!r.forces.is_empty()).then(|| json!({
                    "force": force, "moment": moment, "force_unit": r.force_unit
                }))
            })
        });
        Ok(json!({
            "revision": mesh.revision, "cells": mesh.cells.len(), "nodes": mesh.points.len(),
            "length_unit": mesh.length_unit, "quality": self.summary(chosen,&Metric::Quality,0)?,
            "neighbor_quality": self.summary(&Vec::from_iter(outside),&Metric::Quality,0)?,
            "tags": tags, "names": mesh.names, "materials": materials,
            "connectivity":connectivity,"cylinders":mesh.cylinders,
            "periodic_pairs": mesh.pairs.iter().map(Vec::len).sum::<usize>(),
            "locked_node_ids": mesh.locked.iter().copied()
                .filter(|&v| self.stars[v].iter().any(|i| inside.contains(i)))
                .take(16).map(|v| mesh.node_ids[v]).collect::<Vec<_>>(),
            "locked_nodes": mesh.locked.len(), "analysis": analysis,
            "fields": mesh.fields.keys().collect::<Vec<_>>()
        }))
    }

    fn find(
        &mut self,
        chosen: &[usize],
        m: &Metric,
        [lo, hi]: [Option<f64>; 2],
        below: Option<f64>,
        offset: usize,
    ) -> Result<Value> {
        let unit = self.unit(m, 0)?;
        if below.is_some() && hi.is_some() {
            return Err("choose high or below".into());
        }
        if lo.zip(hi.or(below)).is_some_and(|(a, b)| a > b) {
            return Err("reversed range".into());
        }
        let mut visited = HashSet::new();
        let hits: HashSet<_> = chosen
            .iter()
            .copied()
            .filter(|&i| {
                self.sample(i, m).is_some_and(|x| {
                    lo.is_none_or(|a| x >= a)
                        && hi.is_none_or(|b| x <= b)
                        && below.is_none_or(|b| x < b)
                })
            })
            .collect();
        self.groups.clear();
        self.query += 1;
        for &seed in chosen {
            if !hits.contains(&seed) || !visited.insert(seed) {
                continue;
            }
            let mut group = vec![seed];
            let mut pos = 0;
            while pos < group.len() {
                let i = group[pos];
                for &j in &self.neighbors[i] {
                    if hits.contains(&j)
                        && self.mesh.materials[i] == self.mesh.materials[j]
                        && visited.insert(j)
                    {
                        group.push(j)
                    }
                }
                pos += 1;
            }
            self.groups.push(group);
        }
        self.groups.sort_by_key(|g| std::cmp::Reverse(g.len()));
        let mut page = Vec::new();
        for (k, g) in self.groups.iter().enumerate().skip(offset).take(8) {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &i in g {
                for v in self.mesh.cells[i] {
                    for a in 0..3 {
                        lo[a] = lo[a].min(self.mesh.points[v][a]);
                        hi[a] = hi[a].max(self.mesh.points[v][a]);
                    }
                }
            }
            page.push(json!({
                "handle": format!("{}:{}:{k}",self.mesh.revision,self.query),
                "bounds": [lo,hi], "metric": self.summary(g,m,0)?
            }));
        }
        let picked: HashSet<_> = self.mesh.selection.iter().map(|id| self.ids[id]).collect();
        Ok(
            json!({"unit":unit,"matched":hits.len(),"picked_matched":hits.intersection(&picked).count(),"count":self.groups.len(),"regions":page}),
        )
    }

    pub fn execute(&mut self, revision: u64, request: Request) -> Result<Value> {
        if revision != self.mesh.revision {
            return Err("stale mesh revision".into());
        }
        match request {
            Request::Snapshot => Ok(json!(self.mesh)),
            Request::Interfaces => {
                let mut faces = Vec::new();
                for (i, t) in self.mesh.cells.iter().enumerate() {
                    for f in tet_faces(t) {
                        for &j in &self.neighbors[i] {
                            let labels = [self.mesh.materials[i], self.mesh.materials[j]];
                            if labels[0] < labels[1]
                                && f.iter().all(|v| self.mesh.cells[j].contains(v))
                            {
                                faces.push((f, labels));
                            }
                        }
                    }
                }
                Ok(json!({"interfaces":faces}))
            }
            Request::Split {
                edges,
                max_cells,
                coupled,
            } => self.split(edges, max_cells, coupled),
            Request::Repair { options } => self.propose(options),
            Request::Compare { proposal } => Ok(self.patch(proposal)?.report.clone()),
            Request::Patch { proposal } => Ok(json!(self.patch(proposal)?)),
            Request::Candidate { proposal } => Ok(json!(self.candidate(proposal)?)),
            Request::Apply {
                proposal,
                accept_partial,
            } => self.apply(proposal, accept_partial),
            Request::Undo => self.undo(),
            Request::Values { metric } => Ok(json!({"unit":self.unit(&metric,0)?,
                "values":(0..self.mesh.cells.len()).map(|i|self.sample(i,&metric)).collect::<Vec<_>>()})),
            Request::FaceTraction => Ok(
                json!({"unit":self.unit(&Metric::Traction,0)?,"values":self.face_traction,"owners":self.owners}),
            ),
            Request::Inspect { region } => self.inspect(&self.select(&region)?),
            Request::Resolution {
                region,
                edge_limit,
                min_volume_fraction,
            } => self.resolution(&self.select(&region)?, edge_limit, min_volume_fraction),
            Request::Evaluate {
                metric,
                region,
                offset,
            } => self.summary(&self.select(&region)?, &metric, offset),
            Request::Find {
                metric,
                region,
                range,
                below,
                offset,
            } => self.find(&self.select(&region)?, &metric, range, below, offset),
        }
    }
}
