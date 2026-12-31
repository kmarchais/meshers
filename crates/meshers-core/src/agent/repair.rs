//! Candidate patches are compact. No full-mesh clone or solver call during search.
use super::*;
use crate::boundary;
use foldhash::fast::RandomState;
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Clone, Copy, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Objective {
    Gamma,
    Dihedral,
    Size,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Repair {
    pub region: Region,
    pub objective: Objective,
    pub target: f64,
    pub max_cells: usize,
    pub max_edits: usize,
    pub search_budget: usize,
    #[serde(default)]
    pub size_field: Option<String>,
}

#[derive(Default, Serialize)]
pub(super) struct Patch {
    pub(super) token: u64,
    pub(super) report: Value,
    // Indexed in the base revision. Only edited nodes and replaced cells
    // are recorded, even when the allowed neighborhood is much larger.
    keep_pick: bool,
    pub(super) removed: Vec<usize>,
    pub(super) moved: Vec<(usize, Point)>,
    pub(super) added: Vec<Point>,
    pub(super) cells: Vec<Tet>,
    pub(super) materials: Vec<u32>,
    pub(super) split_faces: Vec<(usize, [Face; 2])>,
    pub(super) new_pairs: Vec<(usize, [usize; 2])>,
}

fn shell(tets: &[Tet]) -> Result<BTreeMap<Face, u8>> {
    Ok(boundary(tets)?
        .into_iter()
        .map(|f| (face_key(f), face_parity(f)))
        .collect())
}

fn scores(points: &[Point], cells: &[Tet], goal: Objective, targets: &[f64]) -> Result<Value> {
    let mut q = f64::INFINITY;
    let mut g = f64::INFINITY;
    let mut d = f64::INFINITY;
    let mut h = 0_f64;
    let mut volume = 0.;
    let mut missed = 0;
    for (i, t) in cells.iter().enumerate() {
        let p = t.map(|v| points[v]);
        let v = determinant(p) / 6.;
        if v <= 0. || !v.is_finite() {
            return Err("nonpositive or invalid candidate volume".into());
        }
        volume += v;
        let gamma = cavity::gamma(p);
        let angle = min_dihedral(p);
        g = g.min(gamma);
        d = d.min(angle);
        q = q.min(quality(p));
        h = h.max(v.cbrt());
        missed += usize::from(match goal {
            Objective::Gamma => gamma < targets[i],
            Objective::Dihedral => angle < targets[i],
            Objective::Size => v.cbrt() > targets[i],
        });
    }
    Ok(json!({"quality":q, "gamma":g, "dihedral":d, "size":h,
        "volume":volume, "violations":missed, "cells":cells.len()}))
}

#[derive(Clone, Copy)]
struct RefineCandidate {
    length: f64,
    cell: usize,
    generation: u32,
    edge: [usize; 2],
}

impl PartialEq for RefineCandidate {
    fn eq(&self, other: &Self) -> bool {
        self.length.total_cmp(&other.length).is_eq()
            && self.cell == other.cell
            && self.generation == other.generation
    }
}

impl Eq for RefineCandidate {}

impl PartialOrd for RefineCandidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for RefineCandidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.length
            .total_cmp(&other.length)
            .then_with(|| other.cell.cmp(&self.cell))
            .then_with(|| self.generation.cmp(&other.generation))
    }
}

fn cell_best_edge(
    points: &[Point],
    t: Tet,
    h: f64,
    fixed: &HashSet<[usize; 2], RandomState>,
) -> Option<(f64, [usize; 2])> {
    if (determinant(t.map(|v| points[v])) / 6.).cbrt() <= h {
        return None;
    }
    let mut best = None;
    let mut longest = 0.;
    for j in 1..4 {
        for &v in &t[..j] {
            let edge = [v.min(t[j]), v.max(t[j])];
            let length = norm(sub(points[edge[0]], points[edge[1]])) / h;
            if length > longest && !fixed.contains(&edge) {
                longest = length;
                best = Some(edge);
            }
        }
    }
    best.map(|edge| (longest, edge))
}

// Split complete interior edge stars. Cutting a patch-shell edge would
// leave a hanging node on a neighbor outside the user's region.
fn refine(
    points: &mut Vec<Point>,
    cells: &mut Vec<Tet>,
    targets: &mut Vec<f64>,
    limit: usize,
    edits: usize,
) -> Result<usize> {
    let mut fixed = HashSet::with_hasher(RandomState::default());
    for [a, b, c] in boundary(cells)? {
        fixed.extend([[a, b], [a, c], [b, c]].map(|mut e| {
            e.sort_unstable();
            e
        }));
    }
    if edits == 0 {
        return Ok(0);
    }
    let mut stars = vec![Vec::new(); points.len()];
    let mut generations = vec![0u32; cells.len()];
    let mut heap = BinaryHeap::new();
    for (i, (&t, &h)) in cells.iter().zip(targets.iter()).enumerate() {
        for v in t {
            stars[v].push(i);
        }
        if let Some((length, edge)) = cell_best_edge(points, t, h, &fixed) {
            heap.push(RefineCandidate {
                length,
                cell: i,
                generation: 0,
                edge,
            });
        }
    }
    let mut incident = Vec::new();
    for count in 0..edits {
        let best = loop {
            let Some(cand) = heap.pop() else {
                break None;
            };
            if generations[cand.cell] == cand.generation {
                break Some(cand.edge);
            }
        };
        let Some([a, b]) = best else { return Ok(count) };
        let (probe, other) = if stars[a].len() <= stars[b].len() {
            (a, b)
        } else {
            (b, a)
        };
        incident.clear();
        for &i in &stars[probe] {
            if cells[i].contains(&other) {
                incident.push(i);
            }
        }
        incident.sort_unstable();
        let mid = points.len();
        points.push(std::array::from_fn(|k| {
            points[a][k] * 0.5 + points[b][k] * 0.5
        }));
        stars.push(Vec::with_capacity(incident.len() * 2));
        for &i in &incident {
            if cells.len() == limit {
                return Err("refinement exceeds patch cell budget".into());
            }
            let t = cells[i];
            let updated = t.map(|v| if v == a { mid } else { v });
            let appended = t.map(|v| if v == b { mid } else { v });
            let new_idx = cells.len();
            let h = targets[i];
            cells[i] = updated;
            cells.push(appended);
            targets.push(h);
            generations[i] += 1;
            generations.push(0);
            if let Some(slot) = stars[a].iter_mut().find(|c| **c == i) {
                *slot = new_idx;
            }
            for v in t {
                if v != a && v != b {
                    stars[v].push(new_idx);
                }
            }
            stars[mid].push(i);
            stars[mid].push(new_idx);
            if let Some((length, edge)) = cell_best_edge(points, updated, h, &fixed) {
                heap.push(RefineCandidate {
                    length,
                    cell: i,
                    generation: generations[i],
                    edge,
                });
            }
            if let Some((length, edge)) = cell_best_edge(points, appended, h, &fixed) {
                heap.push(RefineCandidate {
                    length,
                    cell: new_idx,
                    generation: 0,
                    edge,
                });
            }
        }
    }
    Ok(edits)
}

impl Session {
    pub(super) fn propose(&mut self, options: Repair) -> Result<Value> {
        let Repair {
            region,
            objective,
            target,
            max_cells,
            max_edits,
            search_budget,
            size_field,
        } = options;
        let mesh = &self.mesh;
        if !target.is_finite()
            || target <= 0.
            || max_edits == 0
            || max_edits > 512
            || max_cells > 100_000
            || search_budget > 100_000
        {
            return Err("invalid target or budget (up to 512 edits, 100000 cells and 100000 search states per cavity)".into());
        }
        let chosen = self.select(&region)?;
        if chosen.is_empty() || chosen.len() > max_cells {
            return Err(format!(
                "selected {} cells outside patch budget 1..={max_cells}",
                chosen.len()
            ));
        }
        let mat = mesh.materials[chosen[0]];
        if chosen.iter().any(|&i| mesh.materials[i] != mat) {
            return Err("patch crosses a material interface".into());
        }
        let mut local = HashMap::new();
        let mut nodes = Vec::new();
        let mut cells: Vec<_> = chosen
            .iter()
            .map(|&i| {
                mesh.cells[i].map(|v| {
                    *local.entry(v).or_insert_with(|| {
                        nodes.push(v);
                        nodes.len() - 1
                    })
                })
            })
            .collect();
        let mut points: Vec<_> = nodes.iter().map(|&v| mesh.points[v]).collect();
        let exterior = shell(&cells)?;
        let fixed: HashSet<_> = exterior.keys().flatten().copied().collect();
        if mesh
            .locked
            .iter()
            .filter_map(|v| local.get(v))
            .any(|v| !fixed.contains(v))
        {
            return Err("patch contains a protected interior node".into());
        }
        let mut targets = vec![target; chosen.len()];
        let field_name = size_field.clone();
        if let Some(name) = size_field {
            let f = mesh.fields.get(&name).ok_or("unknown size field")?;
            if !matches!(objective, Objective::Size) || f.unit != mesh.length_unit {
                return Err("size field must use length units and a size objective".into());
            }
            for (h, &i) in targets.iter_mut().zip(&chosen) {
                *h = f.values[i]
                    .filter(|&x| x > 0.)
                    .ok_or("missing or nonpositive patch size")?;
            }
        }
        let before = scores(&points, &cells, objective, &targets)?;
        if before["violations"] == 0 {
            return Err("target already satisfied".into());
        }
        let edits = match objective {
            Objective::Size => refine(&mut points, &mut cells, &mut targets, max_cells, max_edits)?,
            Objective::Gamma | Objective::Dihedral => {
                let floor = if matches!(objective, Objective::Gamma) {
                    target
                } else {
                    1.
                };
                let n =
                    cavity::improve_mesh(&mut points, &mut cells, floor, max_edits, search_budget)?;
                targets.resize(cells.len(), target);
                n
            }
        };
        if edits == 0 {
            return Err(
                "no admissible edit within fixed patch, try another ring or strategy".into(),
            );
        }
        if cells.len() > max_cells
            || shell(&cells)? != exterior
            || fixed.iter().any(|&i| points[i] != mesh.points[nodes[i]])
        {
            return Err("patch budget or oriented boundary changed".into());
        }
        let after = scores(&points, &cells, objective, &targets)?;
        let score = match objective {
            Objective::Gamma => "gamma",
            Objective::Dihedral => "dihedral",
            Objective::Size => "size",
        };
        if !matches!(objective, Objective::Size) && after[score].as_f64() <= before[score].as_f64()
        {
            return Err("gamma search failed to improve requested shape measure".into());
        }
        let moved: Vec<_> = nodes
            .iter()
            .enumerate()
            .filter_map(|(i, &v)| (points[i] != mesh.points[v]).then_some((v, points[i])))
            .collect();
        if !moved.is_empty() {
            let chosen_set: HashSet<usize, RandomState> = chosen.iter().copied().collect();
            for &(v, _) in &moved {
                if self.stars[v].iter().any(|i| !chosen_set.contains(i)) {
                    return Err("moved node affects cells outside patch".into());
                }
            }
        }
        let added = points.split_off(nodes.len());
        let mut old: HashMap<_, _> = chosen.iter().map(|&i| (mesh.cells[i], i)).collect();
        let mut replacements = Vec::new();
        for t in cells {
            let global = t.map(|v| {
                if v < nodes.len() {
                    nodes[v]
                } else {
                    mesh.points.len() + (v - nodes.len())
                }
            });
            if old.remove(&global).is_none() {
                replacements.push(global);
            }
        }
        let mut removed: Vec<_> = old.into_values().collect();
        removed.sort_unstable();
        let keep_pick = region.picked && region.rings == 0;
        let token = self.next_token()?;
        let report = json!({
            "revision": self.mesh.revision, "proposal": token, "objective": objective,
            "search": if matches!(objective,Objective::Size) {"interior_edge_split"} else {"gamma"},
            "target": target, "size_field": field_name, "edits": edits,
            "before": before, "after": after, "moved_nodes": moved.len(),
            "added_nodes": added.len(), "removed_cells": removed.len(),
            "added_cells": replacements.len(), "fixed_shell": true,
            "labels_preserved": true, "selection_preserved": keep_pick,
            "solver_check": "requires fresh solve"
        });
        self.proposal = Some(Patch {
            token,
            report: report.clone(),
            keep_pick,
            removed,
            moved,
            added,
            materials: vec![mat; replacements.len()],
            cells: replacements,
            ..Patch::default()
        });
        Ok(report)
    }

    pub(super) fn next_token(&mut self) -> Result<u64> {
        self.serial = self.serial.checked_add(1).ok_or("proposal ID overflow")?;
        Ok(self.serial)
    }

    pub(super) fn patch(&self, token: u64) -> Result<&Patch> {
        self.proposal
            .as_ref()
            .filter(|p| p.token == token)
            .ok_or("unknown or superseded proposal".into())
    }

    pub(super) fn candidate(&self, token: u64) -> Result<Bundle> {
        let patch = self.patch(token)?;
        let revision = self
            .mesh
            .revision
            .checked_add(1)
            .ok_or("revision overflow")?;
        let selection = if patch.keep_pick {
            self.mesh
                .selection
                .iter()
                .copied()
                .filter(|id| patch.removed.binary_search(&self.ids[id]).is_err())
                .collect()
        } else {
            Vec::new()
        };
        // Avoid cloning analysis and field arrays that are immediately invalidated.
        let mut data = Bundle {
            version: self.mesh.version,
            revision,
            length_unit: self.mesh.length_unit.clone(),
            points: self.mesh.points.clone(),
            cells: self.mesh.cells.clone(),
            node_ids: self.mesh.node_ids.clone(),
            cell_ids: self.mesh.cell_ids.clone(),
            materials: self.mesh.materials.clone(),
            faces: self.mesh.faces.clone(),
            tags: self.mesh.tags.clone(),
            names: self.mesh.names.clone(),
            pairs: self.mesh.pairs.clone(),
            locked: self.mesh.locked.clone(),
            cylinders: self.mesh.cylinders.clone(),
            selection,
            analysis: None,
            fields: BTreeMap::new(),
        };
        data.points.reserve(patch.added.len());
        data.node_ids.reserve(patch.added.len());
        let mut id = data.node_ids.iter().copied().max().unwrap_or_default();
        for &p in &patch.added {
            id = id.checked_add(1).ok_or("node ID overflow")?;
            data.points.push(p);
            data.node_ids.push(id);
        }
        for &(v, p) in &patch.moved {
            data.points[v] = p;
        }
        let mut id = data.cell_ids.iter().copied().max().unwrap_or_default();
        for &i in patch.removed.iter().rev() {
            data.cells.swap_remove(i);
            data.cell_ids.swap_remove(i);
            data.materials.swap_remove(i);
        }
        data.cells.reserve(patch.cells.len());
        data.cell_ids.reserve(patch.cells.len());
        data.materials.reserve(patch.materials.len());
        if patch.keep_pick {
            data.selection.reserve(patch.cells.len());
        }
        for (&t, &mat) in patch.cells.iter().zip(&patch.materials) {
            id = id.checked_add(1).ok_or("cell ID overflow")?;
            data.cells.push(t);
            data.cell_ids.push(id);
            if patch.keep_pick {
                data.selection.push(id);
            }
            data.materials.push(mat);
        }
        for &(k, [first, second]) in &patch.split_faces {
            data.faces[k] = first;
            data.faces.push(second);
            data.tags.push(data.tags[k]);
        }
        for &(axis, pair) in &patch.new_pairs {
            data.pairs[axis].push(pair);
        }
        Ok(data)
    }

    pub(super) fn apply(&mut self, token: u64, accept_partial: bool) -> Result<Value> {
        if !accept_partial && self.patch(token)?.report["after"]["violations"] != 0 {
            return Err("target missed, explicit partial acceptance required".into());
        }
        let candidate = self.candidate(token)?;
        // A relocation keeps all incidence and ID maps. All the cells incident
        // to moved nodes passed the signed volume check during the preview.
        let patch = self.patch(token)?;
        if patch.removed.is_empty() && patch.cells.is_empty() && patch.added.is_empty() {
            self.previous = Some(std::mem::replace(&mut self.mesh, candidate));
            self.proposal = None;
            self.groups.clear();
            self.face_traction.clear();
            self.fields.clear();
            return Ok(json!({"revision":self.mesh.revision,"results_invalidated":true}));
        }
        let mut next = Self::new(candidate)?;
        next.serial = self.serial;
        let old = std::mem::replace(self, next);
        self.previous = Some(old.mesh);
        Ok(json!({"revision":self.mesh.revision,"results_invalidated":true}))
    }

    pub(super) fn undo(&mut self) -> Result<Value> {
        let mut data = self.previous.clone().ok_or("nothing to undo")?;
        data.revision = self
            .mesh
            .revision
            .checked_add(1)
            .ok_or("revision overflow")?;
        if let Some(r) = &mut data.analysis {
            r.revision = data.revision;
        }
        let mut restored = Self::new(data)?;
        restored.serial = self.serial;
        *self = restored;
        Ok(json!({"revision":self.mesh.revision}))
    }
}

#[cfg(test)]
mod bench_tests {
    use super::*;

    fn fnv_u64(hash: &mut u64, x: u64) {
        *hash ^= x;
        *hash = hash.wrapping_mul(0x100000001b3);
    }

    fn kuhn_grid(n: usize) -> (Vec<Point>, Vec<Tet>) {
        let m = n + 1;
        let vid = |i: usize, j: usize, k: usize| (i * m + j) * m + k;
        let mut pts = Vec::with_capacity(m * m * m);
        for i in 0..m {
            for j in 0..m {
                for k in 0..m {
                    pts.push([i as f64, j as f64, k as f64]);
                }
            }
        }
        let mut tets = Vec::with_capacity(6 * n * n * n);
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    let v000 = vid(i, j, k);
                    let v100 = vid(i + 1, j, k);
                    let v010 = vid(i, j + 1, k);
                    let v110 = vid(i + 1, j + 1, k);
                    let v001 = vid(i, j, k + 1);
                    let v101 = vid(i + 1, j, k + 1);
                    let v011 = vid(i, j + 1, k + 1);
                    let v111 = vid(i + 1, j + 1, k + 1);
                    tets.extend([
                        [v000, v100, v110, v111],
                        [v000, v110, v010, v111],
                        [v000, v010, v011, v111],
                        [v000, v011, v001, v111],
                        [v000, v001, v101, v111],
                        [v000, v101, v100, v111],
                    ]);
                }
            }
        }
        (pts, tets)
    }

    #[test]
    #[ignore]
    fn bench_agent_repair_check() {
        let (base_pts, base_cells) = kuhn_grid(15);
        let base_targets = vec![0.40_f64; base_cells.len()];
        let mut times = Vec::new();
        let mut hash = 0xcbf29ce484222325u64;
        let mut edits_out = 0;
        let mut cells_out = 0;
        for run in 0..3 {
            let mut p = base_pts.clone();
            let mut c = base_cells.clone();
            let mut t = base_targets.clone();
            let start = std::time::Instant::now();
            let edits = refine(&mut p, &mut c, &mut t, 50_000, 300).unwrap();
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            if run == 0 {
                edits_out = edits;
                cells_out = c.len();
                for pt in &p {
                    for x in pt {
                        fnv_u64(&mut hash, x.to_bits());
                    }
                }
                for tet in &c {
                    for &v in tet {
                        fnv_u64(&mut hash, v as u64);
                    }
                }
                for &h in &t {
                    fnv_u64(&mut hash, h.to_bits());
                }
            }
        }
        times.sort_by(f64::total_cmp);
        println!(
            "BENCH agent_repair_refine: cells_in={} edits={} cells_out={} median_ms={:.3} all_ms={:.3?} hash={:016x}",
            base_cells.len(),
            edits_out,
            cells_out,
            times[1],
            times,
            hash
        );

        // Benchmark candidate() with heavy analysis and fields
        let (pts, cells) = kuhn_grid(12);
        let n_cells = cells.len();
        let n_pts = pts.len();
        let mut fields = BTreeMap::new();
        for f in 0..8 {
            fields.insert(
                format!("field_{f}"),
                Field {
                    unit: "mm".into(),
                    values: (0..n_cells)
                        .map(|i| Some(0.4 + (i % 7) as f64 * 0.01))
                        .collect(),
                },
            );
        }
        let analysis = Analysis {
            revision: 0,
            load_case: "lc1".into(),
            step: "s1".into(),
            precision: "float64".into(),
            converged: true,
            stress_unit: "MPa".into(),
            frame: "global".into(),
            stress_location: "raw_cell".into(),
            stress: (0..n_cells as u64)
                .map(|id| (id, [[1., 0., 0.], [0., 2., 0.], [0., 0., 3.]]))
                .collect(),
            displacement: (0..n_pts as u64)
                .map(|id| (id, [0.01, 0.02, 0.03]))
                .collect(),
            free_tags: vec![0],
            forces: (0..n_pts as u64).map(|id| (id, [1., 2., 3.])).collect(),
            force_unit: Some("N".into()),
        };
        let bundle = Bundle {
            version: 1,
            revision: 0,
            length_unit: "mm".into(),
            points: pts,
            cells,
            node_ids: vec![],
            cell_ids: vec![],
            materials: vec![],
            faces: vec![],
            tags: vec![],
            names: BTreeMap::new(),
            pairs: vec![],
            locked: vec![],
            cylinders: vec![],
            selection: (0..n_cells as u64).collect(),
            analysis: Some(analysis),
            fields,
        };
        let mut session = Session::new(bundle).unwrap();
        let report = session
            .propose(Repair {
                region: Region::default(),
                objective: Objective::Size,
                target: 0.4,
                max_cells: 50_000,
                max_edits: 8,
                search_budget: 100,
                size_field: None,
            })
            .unwrap();
        let token = report["proposal"].as_u64().unwrap();
        let mut ctimes = Vec::new();
        let mut chash = 0xcbf29ce484222325u64;
        for run in 0..5 {
            let start = std::time::Instant::now();
            let mut last = None;
            for _ in 0..20 {
                last = Some(session.candidate(token).unwrap());
            }
            ctimes.push(start.elapsed().as_secs_f64() * 1000.0);
            if run == 0 {
                let cand = last.unwrap();
                fnv_u64(&mut chash, cand.revision);
                fnv_u64(&mut chash, cand.points.len() as u64);
                fnv_u64(&mut chash, cand.cells.len() as u64);
                fnv_u64(&mut chash, cand.selection.len() as u64);
                assert!(cand.analysis.is_none());
                assert!(cand.fields.is_empty());
            }
        }
        ctimes.sort_by(f64::total_cmp);
        println!(
            "BENCH agent_candidate_20x: cells={} median_ms={:.3} all_ms={:.3?} hash={:016x}",
            n_cells, ctimes[2], ctimes, chash
        );
    }
}
