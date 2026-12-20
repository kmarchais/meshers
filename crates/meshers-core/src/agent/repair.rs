//! Candidate patches are compact. No full-mesh clone or solver call during search.
use super::*;
use crate::boundary;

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

// Split complete interior edge stars. Cutting a patch-shell edge would
// leave a hanging node on a neighbor outside the user's region.
fn refine(
    points: &mut Vec<Point>,
    cells: &mut Vec<Tet>,
    targets: &mut Vec<f64>,
    limit: usize,
    edits: usize,
) -> Result<usize> {
    let mut fixed = HashSet::new();
    for [a, b, c] in boundary(cells)? {
        fixed.extend([[a, b], [a, c], [b, c]].map(|mut e| {
            e.sort_unstable();
            e
        }));
    }
    for count in 0..edits {
        let mut best = None;
        let mut longest = 0.;
        for (t, &h) in cells.iter().zip(targets.iter()) {
            if (determinant(t.map(|v| points[v])) / 6.).cbrt() <= h {
                continue;
            }
            for j in 1..4 {
                for &v in &t[..j] {
                    let [a, b] = [v.min(t[j]), v.max(t[j])];
                    let length = norm(sub(points[a], points[b])) / h;
                    if length > longest && !fixed.contains(&[a, b]) {
                        longest = length;
                        best = Some([a, b]);
                    }
                }
            }
        }
        let Some([a, b]) = best else { return Ok(count) };
        let mid = points.len();
        points.push(std::array::from_fn(|k| {
            points[a][k] * 0.5 + points[b][k] * 0.5
        }));
        for i in 0..cells.len() {
            let t = cells[i];
            if t.contains(&a) && t.contains(&b) {
                if cells.len() == limit {
                    return Err("refinement exceeds patch cell budget".into());
                }
                cells[i] = t.map(|v| if v == a { mid } else { v });
                cells.push(t.map(|v| if v == b { mid } else { v }));
                targets.push(targets[i]);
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
        for &(v, _) in &moved {
            if self.stars[v].iter().any(|i| !chosen.contains(i)) {
                return Err("moved node affects cells outside patch".into());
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
        let mut data = self.mesh.clone();
        data.revision = data.revision.checked_add(1).ok_or("revision overflow")?;
        data.analysis = None;
        data.fields.clear();
        if patch.keep_pick {
            data.selection
                .retain(|id| patch.removed.binary_search(&self.ids[id]).is_err());
        } else {
            data.selection.clear();
        }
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
