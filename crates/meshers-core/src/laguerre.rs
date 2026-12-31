//! Conforming power-diagram cuts of a piecewise linear solid.
use crate::{MeshingError, Point, Tet, determinant, dot, lerp, sub};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

mod improve;

type Face = [usize; 3];
type FastHashMap<K, V> = HashMap<K, V, foldhash::fast::RandomState>;
type FastHashSet<K> = HashSet<K, foldhash::fast::RandomState>;

const BVH_LEAF_SIZE: usize = 8;
const BVH_MIDPOINT_MAX_DEPTH: usize = 40;
const BVH_STACK_CAP: usize = 128;
const PARALLEL_TET_THRESHOLD: usize = 1024;
const PARALLEL_POINT_THRESHOLD: usize = 1024;
const PARALLEL_CHUNK_TETS: usize = 256;

/// A conforming Tet4 partition. Region IDs index the input sites.
#[derive(Clone, Debug)]
pub struct Partition {
    pub points: Vec<Point>,
    pub tetrahedra: Vec<Tet>,
    pub regions: Vec<u32>,
    pub surface: Vec<Face>,
    /// Index into the original boundary triangle array for each output triangle.
    pub surface_parents: Vec<usize>,
    sites: Vec<Point>,
    weights: Vec<f64>,
    site_bvh: Arc<SiteBvh>,
    eps: f64,
    periodic: [bool; 3],
    bounds: [Point; 2],
}

fn invalid(message: &str) -> MeshingError {
    MeshingError::InvalidOptions(message.into())
}

fn failed(message: &str) -> MeshingError {
    MeshingError::GenerationFailed(message.into())
}

#[inline]
fn site_power(site: Point, weight: f64, p: Point) -> f64 {
    let v = sub(p, site);
    dot(v, v) - weight
}

#[inline]
fn point_box_dist2(p: Point, lo: Point, hi: Point) -> f64 {
    let dx = (lo[0] - p[0]).max(p[0] - hi[0]).max(0.0);
    let dy = (lo[1] - p[1]).max(p[1] - hi[1]).max(0.0);
    let dz = (lo[2] - p[2]).max(p[2] - hi[2]).max(0.0);
    dx * dx + dy * dy + dz * dz
}

#[inline]
fn aabb_box_dist2(a_lo: Point, a_hi: Point, b_lo: Point, b_hi: Point) -> f64 {
    let dx = (b_lo[0] - a_hi[0]).max(a_lo[0] - b_hi[0]).max(0.0);
    let dy = (b_lo[1] - a_hi[1]).max(a_lo[1] - b_hi[1]).max(0.0);
    let dz = (b_lo[2] - a_hi[2]).max(a_lo[2] - b_hi[2]).max(0.0);
    dx * dx + dy * dy + dz * dz
}

#[derive(Clone, Copy, Debug)]
struct SiteNode {
    lo: Point,
    hi: Point,
    max_weight: f64,
    /// Leaf: first index in `items`. Inner: index of right child (left is `index + 1`).
    first: u32,
    /// Leaf: item count (> 0). Inner: 0.
    count: u32,
}

#[derive(Clone, Copy, Debug)]
struct SiteItem {
    point: Point,
    weight: f64,
    id: u32,
}

impl SiteItem {
    #[inline]
    fn power(&self, p: Point) -> f64 {
        site_power(self.point, self.weight, p)
    }
}

/// Contiguous bounding volume hierarchy over weighted Laguerre sites.
///
/// For any node with bounding box `[lo, hi]` and maximum site weight `max_weight`,
/// IEEE-754 monotonicity guarantees that for every site `i` in the subtree and any point `p`:
/// `point_box_dist2(p, lo, hi) - max_weight <= power(i, p)`.
#[derive(Clone, Debug)]
pub(super) struct SiteBvh {
    nodes: Vec<SiteNode>,
    items: Vec<SiteItem>,
}

impl SiteBvh {
    fn new(sites: &[Point], weights: &[f64]) -> Self {
        let mut items: Vec<SiteItem> = sites
            .iter()
            .zip(weights)
            .enumerate()
            .map(|(id, (&point, &weight))| SiteItem {
                point,
                weight,
                id: id as u32,
            })
            .collect();
        let mut nodes = Vec::with_capacity((2 * items.len() / BVH_LEAF_SIZE).max(1) + 1);
        if !items.is_empty() {
            let len = items.len();
            Self::build(&mut nodes, &mut items, 0, len, 0);
        }
        Self { nodes, items }
    }

    fn build(
        nodes: &mut Vec<SiteNode>,
        items: &mut [SiteItem],
        start: usize,
        end: usize,
        depth: usize,
    ) -> usize {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let mut max_weight = f64::NEG_INFINITY;
        for item in &items[start..end] {
            for k in 0..3 {
                lo[k] = lo[k].min(item.point[k]);
                hi[k] = hi[k].max(item.point[k]);
            }
            max_weight = max_weight.max(item.weight);
        }
        let index = nodes.len();
        nodes.push(SiteNode {
            lo,
            hi,
            max_weight,
            first: start as u32,
            count: (end - start) as u32,
        });
        if end - start > BVH_LEAF_SIZE {
            let mut axis = 0;
            let mut best_span = hi[0] - lo[0];
            for k in 1..3 {
                let span = hi[k] - lo[k];
                if span > best_span {
                    best_span = span;
                    axis = k;
                }
            }
            let split =
                if depth < BVH_MIDPOINT_MAX_DEPTH && best_span > 0.0 && best_span.is_finite() {
                    let mid = lo[axis] + 0.5 * best_span;
                    let mut left = start;
                    let mut right = end;
                    while left < right {
                        if items[left].point[axis] < mid {
                            left += 1;
                        } else {
                            right -= 1;
                            items.swap(left, right);
                        }
                    }
                    if left > start && left < end {
                        left
                    } else {
                        let middle = (start + end) / 2;
                        items[start..end].select_nth_unstable_by(middle - start, |a, b| {
                            a.point[axis].total_cmp(&b.point[axis])
                        });
                        middle
                    }
                } else {
                    let middle = (start + end) / 2;
                    items[start..end].select_nth_unstable_by(middle - start, |a, b| {
                        a.point[axis].total_cmp(&b.point[axis])
                    });
                    middle
                };
            Self::build(nodes, items, start, split, depth + 1);
            let right = Self::build(nodes, items, split, end, depth + 1);
            nodes[index].first = right as u32;
            nodes[index].count = 0;
        }
        index
    }

    /// Exact winning site and minimum power at `p`, breaking ties by smallest site index.
    fn winner(&self, p: Point) -> (usize, f64) {
        let mut best_id = usize::MAX;
        let mut best_power = f64::INFINITY;
        let root = &self.nodes[0];
        let root_lb = point_box_dist2(p, root.lo, root.hi) - root.max_weight;
        let mut stack = [(0usize, 0.0f64); BVH_STACK_CAP];
        let mut top = 1usize;
        stack[0] = (0, root_lb);

        while top > 0 {
            top -= 1;
            let (idx, lb) = stack[top];
            // Strict `>`: equality may still hold a tie with a smaller site index.
            if lb > best_power {
                continue;
            }
            let node = &self.nodes[idx];
            if node.count > 0 {
                let first = node.first as usize;
                let end = first + node.count as usize;
                for item in &self.items[first..end] {
                    let pow = item.power(p);
                    let id = item.id as usize;
                    if pow < best_power || (pow == best_power && id < best_id) {
                        best_power = pow;
                        best_id = id;
                    }
                }
            } else {
                let left = idx + 1;
                let right = node.first as usize;
                let ln = &self.nodes[left];
                let rn = &self.nodes[right];
                let lb_left = point_box_dist2(p, ln.lo, ln.hi) - ln.max_weight;
                let lb_right = point_box_dist2(p, rn.lo, rn.hi) - rn.max_weight;
                if lb_left <= lb_right {
                    if lb_right <= best_power {
                        stack[top] = (right, lb_right);
                        top += 1;
                    }
                    if lb_left <= best_power {
                        stack[top] = (left, lb_left);
                        top += 1;
                    }
                } else {
                    if lb_left <= best_power {
                        stack[top] = (left, lb_left);
                        top += 1;
                    }
                    if lb_right <= best_power {
                        stack[top] = (right, lb_right);
                        top += 1;
                    }
                }
            }
        }
        (best_id, best_power)
    }

    /// Exact minimum power over all sites at `p`.
    fn min_power(&self, p: Point) -> f64 {
        let mut best_power = f64::INFINITY;
        let root = &self.nodes[0];
        let root_lb = point_box_dist2(p, root.lo, root.hi) - root.max_weight;
        let mut stack = [(0usize, 0.0f64); BVH_STACK_CAP];
        let mut top = 1usize;
        stack[0] = (0, root_lb);

        while top > 0 {
            top -= 1;
            let (idx, lb) = stack[top];
            if lb >= best_power {
                continue;
            }
            let node = &self.nodes[idx];
            if node.count > 0 {
                let first = node.first as usize;
                let end = first + node.count as usize;
                for item in &self.items[first..end] {
                    let pow = item.power(p);
                    if pow < best_power {
                        best_power = pow;
                    }
                }
            } else {
                let left = idx + 1;
                let right = node.first as usize;
                let ln = &self.nodes[left];
                let rn = &self.nodes[right];
                let lb_left = point_box_dist2(p, ln.lo, ln.hi) - ln.max_weight;
                let lb_right = point_box_dist2(p, rn.lo, rn.hi) - rn.max_weight;
                if lb_left <= lb_right {
                    if lb_right < best_power {
                        stack[top] = (right, lb_right);
                        top += 1;
                    }
                    if lb_left < best_power {
                        stack[top] = (left, lb_left);
                        top += 1;
                    }
                } else {
                    if lb_left < best_power {
                        stack[top] = (left, lb_left);
                        top += 1;
                    }
                    if lb_right < best_power {
                        stack[top] = (right, lb_right);
                        top += 1;
                    }
                }
            }
        }
        best_power
    }

    /// Returns `true` iff any site `i` satisfies `power(i, p) + eps < level`.
    pub(super) fn has_power_below(&self, p: Point, level: f64, eps: f64) -> bool {
        let root = &self.nodes[0];
        let root_lb = point_box_dist2(p, root.lo, root.hi) - root.max_weight;
        if root_lb + eps >= level || !(root_lb + eps).is_finite() {
            return false;
        }
        let mut stack = [(0usize, 0.0f64); BVH_STACK_CAP];
        let mut top = 1usize;
        stack[0] = (0, root_lb);

        while top > 0 {
            top -= 1;
            let (idx, lb) = stack[top];
            if lb + eps >= level || !(lb + eps).is_finite() {
                continue;
            }
            let node = &self.nodes[idx];
            if node.count > 0 {
                let first = node.first as usize;
                let end = first + node.count as usize;
                for item in &self.items[first..end] {
                    if item.power(p) + eps < level {
                        return true;
                    }
                }
            } else {
                let left = idx + 1;
                let right = node.first as usize;
                let ln = &self.nodes[left];
                let rn = &self.nodes[right];
                let lb_left = point_box_dist2(p, ln.lo, ln.hi) - ln.max_weight;
                let lb_right = point_box_dist2(p, rn.lo, rn.hi) - rn.max_weight;
                if lb_left <= lb_right {
                    if lb_right + eps < level {
                        stack[top] = (right, lb_right);
                        top += 1;
                    }
                    if lb_left + eps < level {
                        stack[top] = (left, lb_left);
                        top += 1;
                    }
                } else {
                    if lb_left + eps < level {
                        stack[top] = (left, lb_left);
                        top += 1;
                    }
                    if lb_right + eps < level {
                        stack[top] = (right, lb_right);
                        top += 1;
                    }
                }
            }
        }
        false
    }

    /// Collect all sites not strictly beaten by `winner` (with margin `limits[k] = power(winner, p_k) + 4*eps`)
    /// at all four corners of the tetrahedron. Returns candidates sorted by ascending site index.
    fn query_single_winner(
        &self,
        points: [Point; 4],
        tet_lo: Point,
        tet_hi: Point,
        winner: usize,
        limits: [f64; 4],
        out: &mut Vec<usize>,
    ) {
        out.clear();
        let max_limit = limits[0].max(limits[1]).max(limits[2]).max(limits[3]);
        let mut stack = [0usize; BVH_STACK_CAP];
        let mut top = 1usize;
        stack[0] = 0;

        while top > 0 {
            top -= 1;
            let idx = stack[top];
            let node = &self.nodes[idx];
            if max_limit < aabb_box_dist2(tet_lo, tet_hi, node.lo, node.hi) - node.max_weight {
                continue;
            }
            if limits[0] < point_box_dist2(points[0], node.lo, node.hi) - node.max_weight
                && limits[1] < point_box_dist2(points[1], node.lo, node.hi) - node.max_weight
                && limits[2] < point_box_dist2(points[2], node.lo, node.hi) - node.max_weight
                && limits[3] < point_box_dist2(points[3], node.lo, node.hi) - node.max_weight
            {
                continue;
            }
            if node.count > 0 {
                let first = node.first as usize;
                let end = first + node.count as usize;
                for item in &self.items[first..end] {
                    let id = item.id as usize;
                    if id == winner {
                        out.push(id);
                        continue;
                    }
                    if !(limits[0] < item.power(points[0])
                        && limits[1] < item.power(points[1])
                        && limits[2] < item.power(points[2])
                        && limits[3] < item.power(points[3]))
                    {
                        out.push(id);
                    }
                }
            } else {
                stack[top] = node.first as usize;
                stack[top + 1] = idx + 1;
                top += 2;
            }
        }
        if out.len() > 1 {
            out.sort_unstable();
        }
    }

    /// Collect all sites not strictly beaten by any winner in `limits` at all four corners.
    /// Returns candidates sorted by ascending site index.
    fn query_multi_winner(
        &self,
        points: [Point; 4],
        tet_lo: Point,
        tet_hi: Point,
        limits: &[[f64; 4]],
        out: &mut Vec<usize>,
    ) {
        out.clear();
        let best_max_limit = limits
            .iter()
            .map(|l| l[0].max(l[1]).max(l[2]).max(l[3]))
            .fold(f64::INFINITY, f64::min);
        let mut stack = [0usize; BVH_STACK_CAP];
        let mut top = 1usize;
        stack[0] = 0;

        while top > 0 {
            top -= 1;
            let idx = stack[top];
            let node = &self.nodes[idx];
            if best_max_limit < aabb_box_dist2(tet_lo, tet_hi, node.lo, node.hi) - node.max_weight {
                continue;
            }
            let lb0 = point_box_dist2(points[0], node.lo, node.hi) - node.max_weight;
            let lb1 = point_box_dist2(points[1], node.lo, node.hi) - node.max_weight;
            let lb2 = point_box_dist2(points[2], node.lo, node.hi) - node.max_weight;
            let lb3 = point_box_dist2(points[3], node.lo, node.hi) - node.max_weight;
            if limits
                .iter()
                .any(|l| l[0] < lb0 && l[1] < lb1 && l[2] < lb2 && l[3] < lb3)
            {
                continue;
            }
            if node.count > 0 {
                let first = node.first as usize;
                let end = first + node.count as usize;
                for item in &self.items[first..end] {
                    let s0 = item.power(points[0]);
                    let s1 = item.power(points[1]);
                    let s2 = item.power(points[2]);
                    let s3 = item.power(points[3]);
                    if !limits
                        .iter()
                        .any(|l| l[0] < s0 && l[1] < s1 && l[2] < s2 && l[3] < s3)
                    {
                        out.push(item.id as usize);
                    }
                }
            } else {
                stack[top] = node.first as usize;
                stack[top + 1] = idx + 1;
                top += 2;
            }
        }
        out.sort_unstable();
    }
}

// Each face loop is outward oriented. The mask records the smallest simplex
// of the parent tetrahedron containing a vertex, even at an exact tie.
#[derive(Clone, Copy)]
struct Vertex {
    point: Point,
    mask: u8,
}

#[derive(Default)]
struct PolyScratch {
    vertices: Vec<Vertex>,
    face_verts: Vec<usize>,
    face_offsets: Vec<usize>,
    next_verts: Vec<usize>,
    next_offsets: Vec<usize>,
    d: Vec<f64>,
    cuts: Vec<((usize, usize), usize)>,
    rim: Vec<(usize, usize)>,
    loop_ids: Vec<usize>,
    cap: Vec<usize>,
    ids: Vec<usize>,
    ring: Vec<usize>,
}

impl PolyScratch {
    fn reset_tet(&mut self, points: [Point; 4]) {
        self.vertices.clear();
        for (i, point) in points.into_iter().enumerate() {
            self.vertices.push(Vertex {
                point,
                mask: 1 << i,
            });
        }
        self.face_verts.clear();
        self.face_verts
            .extend_from_slice(&[1, 2, 3, 0, 3, 2, 0, 1, 3, 0, 2, 1]);
        self.face_offsets.clear();
        self.face_offsets.extend_from_slice(&[0, 3, 6, 9, 12]);
    }

    // Subtracting two powers gives an affine function, so interpolation
    // along a segment finds the exact cut of the linear solid.
    fn clip(&mut self, plane: &impl Fn(Point) -> f64, eps: f64) -> Result<bool, MeshingError> {
        self.d.clear();
        self.d.extend(self.vertices.iter().map(|v| plane(v.point)));
        let mut has_neg = false;
        let mut has_pos = false;
        for &i in &self.face_verts {
            let di = self.d[i];
            if di < -eps {
                has_neg = true;
            } else if di > eps {
                has_pos = true;
            }
        }
        if !has_neg {
            return Ok(false);
        }
        if !has_pos {
            return Ok(true);
        }

        let d_len = self.d.len();
        self.cuts.clear();
        self.rim.clear();
        self.next_verts.clear();
        self.next_offsets.clear();
        self.next_offsets.push(0);

        let face_count = self.face_offsets.len() - 1;
        for fi in 0..face_count {
            let start = self.face_offsets[fi];
            let end = self.face_offsets[fi + 1];
            let len = end - start;
            self.loop_ids.clear();
            for k in 0..len {
                let a = self.face_verts[start + k];
                let b = self.face_verts[start + if k + 1 < len { k + 1 } else { 0 }];
                let da = self.d[a];
                let db = self.d[b];
                if da <= eps {
                    self.loop_ids.push(a);
                }
                if (da < -eps && db > eps) || (db < -eps && da > eps) {
                    let key = (a.min(b), a.max(b));
                    let i = if let Some(&(_, id)) = self.cuts.iter().find(|&&(k, _)| k == key) {
                        id
                    } else {
                        let va = self.vertices[a];
                        let vb = self.vertices[b];
                        let id = self.vertices.len();
                        self.vertices.push(Vertex {
                            point: lerp(va.point, vb.point, da / (da - db)),
                            mask: va.mask | vb.mask,
                        });
                        self.cuts.push((key, id));
                        id
                    };
                    self.loop_ids.push(i);
                }
            }
            let loop_len = self.loop_ids.len();
            if loop_len >= 3 {
                for k in 0..loop_len {
                    let a = self.loop_ids[k];
                    let b = self.loop_ids[if k + 1 < loop_len { k + 1 } else { 0 }];
                    let on_a = a >= d_len || self.d[a].abs() <= eps;
                    let on_b = b >= d_len || self.d[b].abs() <= eps;
                    if on_a && on_b {
                        if let Some(slot) = self.rim.iter_mut().find(|(key, _)| *key == b) {
                            slot.1 = a;
                        } else {
                            self.rim.push((b, a));
                        }
                    }
                }
                self.next_verts.extend_from_slice(&self.loop_ids);
                self.next_offsets.push(self.next_verts.len());
            }
        }
        let Some(first) = self.rim.iter().map(|&(k, _)| k).min() else {
            return Err(failed("missing power cut polygon"));
        };
        self.cap.clear();
        self.cap.push(first);
        let mut current = first;
        while let Some(pos) = self.rim.iter().position(|&(k, _)| k == current) {
            current = self.rim.swap_remove(pos).1;
            if current == first {
                break;
            }
            self.cap.push(current);
        }
        if current != first || !self.rim.is_empty() || self.cap.len() < 3 {
            return Err(failed("inconsistent power cut polygon"));
        }
        self.next_verts.extend_from_slice(&self.cap);
        self.next_offsets.push(self.next_verts.len());
        std::mem::swap(&mut self.face_verts, &mut self.next_verts);
        std::mem::swap(&mut self.face_offsets, &mut self.next_offsets);
        Ok(true)
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct SimplexKey {
    ids: [usize; 4],
    len: u8,
}

#[inline]
fn support_key(tet: Tet, mask: u8) -> SimplexKey {
    let mut ids = [0usize; 4];
    let mut len = 0usize;
    for (i, &v) in tet.iter().enumerate() {
        if mask & (1 << i) != 0 {
            ids[len] = v;
            len += 1;
        }
    }
    ids[..len].sort_unstable();
    SimplexKey {
        ids,
        len: len as u8,
    }
}

#[derive(Clone, PartialEq, Eq, Hash)]
enum TiedKey {
    Inline([u32; 4], u8),
    Heap(Vec<u32>),
}

type VertexKey = (SimplexKey, TiedKey);

#[inline]
fn build_tied_key(
    sites: &[Point],
    weights: &[f64],
    owner: usize,
    point: Point,
    candidates: &[usize],
    tol: f64,
    min_len: usize,
) -> Result<TiedKey, MeshingError> {
    let level = site_power(sites[owner], weights[owner], point);
    let mut inline = [0u32; 4];
    let mut count = 0usize;
    let mut heap: Option<Vec<u32>> = None;
    for &j in candidates {
        if (site_power(sites[j], weights[j], point) - level).abs() <= tol {
            let id = j as u32;
            if let Some(vec) = &mut heap {
                vec.push(id);
            } else if count < 4 {
                inline[count] = id;
                count += 1;
            } else {
                let mut vec = Vec::with_capacity(8);
                vec.extend_from_slice(&inline);
                vec.push(id);
                heap = Some(vec);
            }
        }
    }
    let tied_len = heap.as_ref().map_or(count, Vec::len);
    if tied_len < min_len {
        return Err(failed("ambiguous power vertex"));
    }
    Ok(match heap {
        Some(vec) => TiedKey::Heap(vec),
        None => TiedKey::Inline(inline, count as u8),
    })
}

struct PreparedVertex {
    point: Point,
    simplex: SimplexKey,
    tied: TiedKey,
}

struct PreparedPoly {
    owner: u32,
    vert_count: u32,
    face_start: u32,
    face_end: u32,
}

enum TetWork {
    Uncut {
        tet: Tet,
        owner: u32,
        volume6: f64,
    },
    Cut {
        tet: Tet,
        volume6: f64,
        poly_start: u32,
        poly_end: u32,
    },
}

struct ChunkResult {
    works: Vec<TetWork>,
    polys: Vec<PreparedPoly>,
    verts: Vec<PreparedVertex>,
    face_verts: Vec<u32>,
    face_masks: Vec<u8>,
    face_offsets: Vec<u32>,
}

#[allow(clippy::too_many_arguments)]
fn find_tet_candidates(
    bvh: &SiteBvh,
    sites: &[Point],
    weights: &[f64],
    vertex_winners: &[(usize, f64)],
    tet: Tet,
    points: [Point; 4],
    eps: f64,
    candidates: &mut Vec<usize>,
) -> Option<usize> {
    let mut tet_lo = points[0];
    let mut tet_hi = points[0];
    for &p in &points[1..] {
        for k in 0..3 {
            tet_lo[k] = tet_lo[k].min(p[k]);
            tet_hi[k] = tet_hi[k].max(p[k]);
        }
    }
    let w0 = vertex_winners[tet[0]];
    let w1 = vertex_winners[tet[1]];
    let w2 = vertex_winners[tet[2]];
    let w3 = vertex_winners[tet[3]];
    let tol = eps * 4.;

    if w0.0 == w1.0 && w0.0 == w2.0 && w0.0 == w3.0 {
        let limits = [w0.1 + tol, w1.1 + tol, w2.1 + tol, w3.1 + tol];
        bvh.query_single_winner(points, tet_lo, tet_hi, w0.0, limits, candidates);
        if candidates.len() == 1 {
            return Some(w0.0);
        }
    } else {
        let winners = [w0, w1, w2, w3];
        let mut unique_ids = [0usize; 4];
        let mut unique_limits = [[0.0f64; 4]; 4];
        let mut u_len = 0usize;
        for &(wid, _) in &winners {
            if !unique_ids[..u_len].contains(&wid) {
                unique_ids[u_len] = wid;
                for (c, &p) in points.iter().enumerate() {
                    let pow = if winners[c].0 == wid {
                        winners[c].1
                    } else {
                        site_power(sites[wid], weights[wid], p)
                    };
                    unique_limits[u_len][c] = pow + tol;
                }
                u_len += 1;
            }
        }
        bvh.query_multi_winner(points, tet_lo, tet_hi, &unique_limits[..u_len], candidates);
    }
    None
}

fn prepare_chunk(
    tets: &[Tet],
    points_all: &[Point],
    sites: &[Point],
    weights: &[f64],
    bvh: &SiteBvh,
    vertex_winners: &[(usize, f64)],
    eps: f64,
) -> Result<ChunkResult, MeshingError> {
    let mut chunk = ChunkResult {
        works: Vec::with_capacity(tets.len()),
        polys: Vec::new(),
        verts: Vec::new(),
        face_verts: Vec::new(),
        face_masks: Vec::new(),
        face_offsets: vec![0],
    };
    let mut candidates = Vec::with_capacity(16);
    let mut cand_scores: Vec<[f64; 4]> = Vec::with_capacity(16);
    let mut poly = PolyScratch::default();
    let tol = eps * 4.;

    for &tet in tets {
        let points = tet.map(|i| points_all[i]);
        let volume6 = determinant(points);
        if !volume6.is_finite() || volume6 <= 0. {
            return Err(invalid("expected positively oriented Tet4 cells"));
        }
        if let Some(owner) = find_tet_candidates(
            bvh,
            sites,
            weights,
            vertex_winners,
            tet,
            points,
            eps,
            &mut candidates,
        ) {
            chunk.works.push(TetWork::Uncut {
                tet,
                owner: owner as u32,
                volume6,
            });
            continue;
        }

        let poly_start = chunk.polys.len() as u32;
        let n_candidates = candidates.len();
        cand_scores.clear();
        for &cid in &candidates {
            let sc = sites[cid];
            let wc = weights[cid];
            cand_scores.push(points.map(|p| site_power(sc, wc, p)));
        }
        'grain: for ci in 0..n_candidates {
            let sc_i = cand_scores[ci];
            // A candidate strictly beaten by another candidate at all four corners cannot survive.
            if (0..n_candidates).any(|cj| {
                cj != ci
                    && cand_scores[cj][0] + tol < sc_i[0]
                    && cand_scores[cj][1] + tol < sc_i[1]
                    && cand_scores[cj][2] + tol < sc_i[2]
                    && cand_scores[cj][3] + tol < sc_i[3]
            }) {
                continue 'grain;
            }
            let i = candidates[ci];
            poly.reset_tet(points);
            for (cj, &j) in candidates.iter().enumerate() {
                if ci == cj {
                    continue;
                }
                let si = sites[i];
                let wi = weights[i];
                let sj = sites[j];
                let wj = weights[j];
                if !poly.clip(&|p| site_power(si, wi, p) - site_power(sj, wj, p), eps)? {
                    continue 'grain;
                }
            }

            let n_verts = poly.vertices.len();
            poly.ids.clear();
            poly.ids.resize(n_verts, usize::MAX);
            let vert_start = chunk.verts.len();
            for &vi in &poly.face_verts {
                if poly.ids[vi] != usize::MAX {
                    continue;
                }
                let local_id = chunk.verts.len() - vert_start;
                poly.ids[vi] = local_id;
                let v = poly.vertices[vi];
                let simplex = support_key(tet, v.mask);
                let tied = if simplex.len == 1 {
                    TiedKey::Inline([0; 4], 0)
                } else {
                    build_tied_key(
                        sites,
                        weights,
                        i,
                        v.point,
                        &candidates,
                        tol,
                        simplex.len as usize,
                    )?
                };
                chunk.verts.push(PreparedVertex {
                    point: v.point,
                    simplex,
                    tied,
                });
            }
            let vert_count = (chunk.verts.len() - vert_start) as u32;
            let face_start = chunk.face_masks.len() as u32;
            let face_count = poly.face_offsets.len() - 1;
            for fi in 0..face_count {
                let f0 = poly.face_offsets[fi];
                let f1 = poly.face_offsets[fi + 1];
                let mut mask = 0u8;
                for &vi in &poly.face_verts[f0..f1] {
                    mask |= poly.vertices[vi].mask;
                    chunk.face_verts.push(poly.ids[vi] as u32);
                }
                chunk.face_masks.push(mask);
                chunk.face_offsets.push(chunk.face_verts.len() as u32);
            }
            let face_end = chunk.face_masks.len() as u32;
            chunk.polys.push(PreparedPoly {
                owner: i as u32,
                vert_count,
                face_start,
                face_end,
            });
        }
        let poly_end = chunk.polys.len() as u32;
        chunk.works.push(TetWork::Cut {
            tet,
            volume6,
            poly_start,
            poly_end,
        });
    }
    Ok(chunk)
}

struct Cuts {
    nodes: FastHashMap<VertexKey, usize>,
    boundary: FastHashMap<Face, usize>,
    on_boundary: Vec<bool>,
    periodic_any: bool,
    vertex_winners: Vec<(usize, f64)>,
    candidates: Vec<usize>,
    poly: PolyScratch,
    mesh: Partition,
}

impl Partition {
    #[inline]
    fn power(&self, i: usize, p: Point) -> f64 {
        site_power(self.sites[i], self.weights[i], p)
    }
}

#[inline]
fn periodic_rank(p: Point) -> f64 {
    dot(p, [1., 2_f64.sqrt(), 3_f64.sqrt()])
}

impl Cuts {
    #[inline]
    fn compare_vertex(&self, a: usize, b: usize) -> std::cmp::Ordering {
        if self.periodic_any {
            periodic_rank(self.mesh.points[a])
                .total_cmp(&periodic_rank(self.mesh.points[b]))
                .then(a.cmp(&b))
        } else {
            a.cmp(&b)
        }
    }

    fn emit_uncut(&mut self, tet: Tet, owner: usize, volume6: f64) -> Result<(), MeshingError> {
        let mut apex = tet[0];
        for &v in &tet[1..] {
            if self.compare_vertex(v, apex).is_lt() {
                apex = v;
            }
        }
        for f in crate::tet_faces(&tet) {
            let mut start = 0usize;
            if self.compare_vertex(f[1], f[start]).is_lt() {
                start = 1;
            }
            if self.compare_vertex(f[2], f[start]).is_lt() {
                start = 2;
            }
            let tri = match start {
                0 => [f[0], f[1], f[2]],
                1 => [f[1], f[2], f[0]],
                _ => [f[2], f[0], f[1]],
            };
            if self.on_boundary[f[0]]
                && self.on_boundary[f[1]]
                && self.on_boundary[f[2]]
                && let Some(&parent) = self.boundary.get(&crate::face_key(f))
            {
                self.mesh.surface.push(tri);
                self.mesh.surface_parents.push(parent);
            }
            if tri[0] != apex {
                let cell = [apex, tri[0], tri[1], tri[2]];
                let v = determinant(cell.map(|i| self.mesh.points[i]));
                if !v.is_finite() || v <= 0. {
                    return Err(failed("degenerate Laguerre tetrahedron"));
                }
                if (v - volume6).abs() > 1e-8 * volume6 {
                    return Err(failed("power partition did not conserve parent volume"));
                }
                self.mesh.tetrahedra.push(cell);
                self.mesh.regions.push(owner as u32);
            }
        }
        Ok(())
    }

    fn emit_poly(&mut self, tet: Tet, owner: usize) -> Result<(), MeshingError> {
        let n_verts = self.poly.vertices.len();
        self.poly.ids.clear();
        self.poly.ids.resize(n_verts, usize::MAX);
        let tol = self.mesh.eps * 4.;

        for &i in &self.poly.face_verts {
            if self.poly.ids[i] != usize::MAX {
                continue;
            }
            let v = self.poly.vertices[i];
            let simplex = support_key(tet, v.mask);
            self.poly.ids[i] = if simplex.len == 1 {
                simplex.ids[0]
            } else {
                // Both adjacent tets and all incident grains must name a
                // junction identically, irrespective of clipping order.
                let tied = build_tied_key(
                    &self.mesh.sites,
                    &self.mesh.weights,
                    owner,
                    v.point,
                    &self.candidates,
                    tol,
                    simplex.len as usize,
                )?;
                *self.nodes.entry((simplex, tied)).or_insert_with(|| {
                    self.mesh.points.push(v.point);
                    self.mesh.points.len() - 1
                })
            };
        }

        // Pulling triangulation restricts to the same fan on every common
        // polygon, even when its two loops have opposite orientations.
        // A linear projection orders translated cap polygons identically.
        // Fall back to the original insertion order for ordinary cuts.
        let mut apex = usize::MAX;
        for &id in &self.poly.ids {
            if id != usize::MAX && (apex == usize::MAX || self.compare_vertex(id, apex).is_lt()) {
                apex = id;
            }
        }

        let face_count = self.poly.face_offsets.len() - 1;
        for fi in 0..face_count {
            let start = self.poly.face_offsets[fi];
            let end = self.poly.face_offsets[fi + 1];
            let mut mask = 0u8;
            self.poly.ring.clear();
            for &vi in &self.poly.face_verts[start..end] {
                mask |= self.poly.vertices[vi].mask;
                self.poly.ring.push(self.poly.ids[vi]);
            }
            let parent = if mask.count_ones() == 3 {
                let s = support_key(tet, mask);
                let key = [s.ids[0], s.ids[1], s.ids[2]];
                if self.on_boundary[key[0]] && self.on_boundary[key[1]] && self.on_boundary[key[2]]
                {
                    self.boundary.get(&key).copied()
                } else {
                    None
                }
            } else {
                None
            };
            let mut start_pos = 0usize;
            for k in 1..self.poly.ring.len() {
                if self
                    .compare_vertex(self.poly.ring[k], self.poly.ring[start_pos])
                    .is_lt()
                {
                    start_pos = k;
                }
            }
            self.poly.ring.rotate_left(start_pos);
            let r0 = self.poly.ring[0];
            for edge in self.poly.ring[1..].windows(2) {
                let tri = [r0, edge[0], edge[1]];
                if let Some(parent) = parent {
                    self.mesh.surface.push(tri);
                    self.mesh.surface_parents.push(parent);
                }
                if r0 != apex {
                    let cell = [apex, tri[0], tri[1], tri[2]];
                    self.mesh.tetrahedra.push(cell);
                    self.mesh.regions.push(owner as u32);
                }
            }
        }
        Ok(())
    }

    fn emit_chunk(&mut self, chunk: ChunkResult) -> Result<(), MeshingError> {
        let mut verts = chunk.verts.into_iter();
        let mut global_ids: Vec<usize> = Vec::with_capacity(32);

        for work in chunk.works {
            match work {
                TetWork::Uncut {
                    tet,
                    owner,
                    volume6,
                } => {
                    self.emit_uncut(tet, owner as usize, volume6)?;
                }
                TetWork::Cut {
                    tet,
                    volume6,
                    poly_start,
                    poly_end,
                } => {
                    let start = self.mesh.tetrahedra.len();
                    for poly in &chunk.polys[poly_start as usize..poly_end as usize] {
                        let owner = poly.owner as usize;
                        global_ids.clear();
                        let mut apex = usize::MAX;
                        for _ in 0..poly.vert_count {
                            let v = verts.next().unwrap();
                            let id = if v.simplex.len == 1 {
                                v.simplex.ids[0]
                            } else {
                                *self.nodes.entry((v.simplex, v.tied)).or_insert_with(|| {
                                    self.mesh.points.push(v.point);
                                    self.mesh.points.len() - 1
                                })
                            };
                            global_ids.push(id);
                            if apex == usize::MAX || self.compare_vertex(id, apex).is_lt() {
                                apex = id;
                            }
                        }

                        for fi in poly.face_start as usize..poly.face_end as usize {
                            let mask = chunk.face_masks[fi];
                            let parent = if mask.count_ones() == 3 {
                                let s = support_key(tet, mask);
                                let key = [s.ids[0], s.ids[1], s.ids[2]];
                                if self.on_boundary[key[0]]
                                    && self.on_boundary[key[1]]
                                    && self.on_boundary[key[2]]
                                {
                                    self.boundary.get(&key).copied()
                                } else {
                                    None
                                }
                            } else {
                                None
                            };
                            let f0 = chunk.face_offsets[fi] as usize;
                            let f1 = chunk.face_offsets[fi + 1] as usize;
                            self.poly.ring.clear();
                            for &local_id in &chunk.face_verts[f0..f1] {
                                self.poly.ring.push(global_ids[local_id as usize]);
                            }
                            let mut start_pos = 0usize;
                            for k in 1..self.poly.ring.len() {
                                if self
                                    .compare_vertex(self.poly.ring[k], self.poly.ring[start_pos])
                                    .is_lt()
                                {
                                    start_pos = k;
                                }
                            }
                            self.poly.ring.rotate_left(start_pos);
                            let r0 = self.poly.ring[0];
                            for edge in self.poly.ring[1..].windows(2) {
                                let tri = [r0, edge[0], edge[1]];
                                if let Some(parent) = parent {
                                    self.mesh.surface.push(tri);
                                    self.mesh.surface_parents.push(parent);
                                }
                                if r0 != apex {
                                    let cell = [apex, tri[0], tri[1], tri[2]];
                                    self.mesh.tetrahedra.push(cell);
                                    self.mesh.regions.push(owner as u32);
                                }
                            }
                        }
                    }
                    let mut sum = 0.;
                    for cell in &self.mesh.tetrahedra[start..] {
                        let v = determinant(cell.map(|i| self.mesh.points[i]));
                        if !v.is_finite() || v <= 0. {
                            return Err(failed("degenerate Laguerre tetrahedron"));
                        }
                        sum += v;
                    }
                    if (sum - volume6).abs() > 1e-8 * volume6 {
                        return Err(failed("power partition did not conserve parent volume"));
                    }
                }
            }
        }
        Ok(())
    }

    fn cut(&mut self, tet: Tet) -> Result<(), MeshingError> {
        let points = tet.map(|i| self.mesh.points[i]);
        let volume6 = determinant(points);
        if !volume6.is_finite() || volume6 <= 0. {
            return Err(invalid("expected positively oriented Tet4 cells"));
        }
        if let Some(owner) = find_tet_candidates(
            &self.mesh.site_bvh,
            &self.mesh.sites,
            &self.mesh.weights,
            &self.vertex_winners,
            tet,
            points,
            self.mesh.eps,
            &mut self.candidates,
        ) {
            return self.emit_uncut(tet, owner, volume6);
        }

        let start = self.mesh.tetrahedra.len();
        let n_candidates = self.candidates.len();
        'grain: for ci in 0..n_candidates {
            let i = self.candidates[ci];
            self.poly.reset_tet(points);
            for cj in 0..n_candidates {
                if ci == cj {
                    continue;
                }
                let j = self.candidates[cj];
                let eps = self.mesh.eps;
                let mesh = &self.mesh;
                if !self
                    .poly
                    .clip(&|p| mesh.power(i, p) - mesh.power(j, p), eps)?
                {
                    continue 'grain;
                }
            }
            self.emit_poly(tet, i)?;
        }
        let mut sum = 0.;
        for cell in &self.mesh.tetrahedra[start..] {
            let v = determinant(cell.map(|i| self.mesh.points[i]));
            if !v.is_finite() || v <= 0. {
                return Err(failed("degenerate Laguerre tetrahedron"));
            }
            sum += v;
        }
        if (sum - volume6).abs() > 1e-8 * volume6 {
            return Err(failed("power partition did not conserve parent volume"));
        }
        Ok(())
    }
}

/// Partition a positive, conforming Tet4 mesh by minimum squared distance
/// minus weight. Supply squared radii for a Laguerre diagram or zero weights
/// for Voronoi. Sites may have empty cells. The exterior skin must be complete.
pub fn partition(
    points: &[Point],
    tetrahedra: &[Tet],
    surface: &[Face],
    sites: &[Point],
    weights: &[f64],
) -> Result<Partition, MeshingError> {
    partition_images(points, tetrahedra, surface, sites, weights, [false; 3])
}

/// Cut with explicitly replicated sites. Regions index the replicated list.
/// Selected axes span the mesh bounding box and must have matching caps.
pub fn partition_images(
    points: &[Point],
    tetrahedra: &[Tet],
    surface: &[Face],
    sites: &[Point],
    weights: &[f64],
    periodic: [bool; 3],
) -> Result<Partition, MeshingError> {
    if sites.is_empty()
        || sites.len() >= u32::MAX as usize
        || sites.len() != weights.len()
        || tetrahedra.is_empty()
        || tetrahedra.iter().flatten().any(|&i| i >= points.len())
        || points
            .iter()
            .chain(sites)
            .flatten()
            .chain(weights)
            .any(|x| !x.is_finite())
    {
        return Err(invalid(
            "expected finite points, valid Tet4 connectivity and one weight per site",
        ));
    }
    // Scale power ties to the solid. A distant empty site must not widen
    // the tolerance between two nearby grains.
    let origin = points[tetrahedra[0][0]];
    let distance2 = |p| {
        let v = sub(p, origin);
        dot(v, v)
    };
    let scale = tetrahedra
        .iter()
        .flatten()
        .map(|&i| distance2(points[i]))
        .fold(0., f64::max);
    let weights: Vec<_> = weights.iter().map(|w| w - weights[0]).collect();
    if !scale.is_finite()
        || scale == 0.
        || sites.iter().any(|&p| !distance2(p).is_finite())
        || weights.iter().any(|w| !w.is_finite())
    {
        return Err(invalid("unrepresentable power scale"));
    }
    let mut seen_sites =
        FastHashSet::with_capacity_and_hasher(sites.len(), foldhash::fast::RandomState::default());
    for &p in sites {
        let key = p.map(|x| if x == 0.0 { 0u64 } else { x.to_bits() });
        if !seen_sites.insert(key) {
            return Err(invalid("site centers must be distinct"));
        }
    }
    let mut boundary = FastHashMap::with_capacity_and_hasher(
        surface.len(),
        foldhash::fast::RandomState::default(),
    );
    let mut on_boundary = vec![false; points.len()];
    for (i, &f) in surface.iter().enumerate() {
        for &v in &f {
            if v < on_boundary.len() {
                on_boundary[v] = true;
            }
        }
        boundary.insert(crate::face_key(f), i);
    }
    if boundary.len() != surface.len() {
        return Err(invalid("expected the complete exterior surface"));
    }
    verify_boundary(points.len(), tetrahedra, surface)
        .map_err(|msg| invalid(msg.unwrap_or("expected the complete exterior surface")))?;

    let mut bounds = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
    for &i in tetrahedra.iter().flatten() {
        for k in 0..3 {
            bounds[0][k] = bounds[0][k].min(points[i][k]);
            bounds[1][k] = bounds[1][k].max(points[i][k]);
        }
    }
    let periodic_any = periodic.contains(&true);
    if periodic_any {
        // Image expansion and cap matching must use the same domain.
        // Unused points can enlarge the box or create spurious seam pairs.
        let mut used = vec![false; points.len()];
        for &i in tetrahedra.iter().flatten() {
            used[i] = true;
        }
        if used.contains(&false) {
            return Err(invalid(
                "periodic partitions require all points to belong to tetrahedra",
            ));
        }
        crate::implicit::periodic_pairs(points, surface, bounds, periodic)
            .map_err(MeshingError::InvalidOptions)?;
    }

    let site_bvh = Arc::new(SiteBvh::new(sites, &weights));
    let vertex_winners: Vec<(usize, f64)> = if points.len() >= PARALLEL_POINT_THRESHOLD {
        points.par_iter().map(|&p| site_bvh.winner(p)).collect()
    } else {
        points.iter().map(|&p| site_bvh.winner(p)).collect()
    };
    let eps = scale * 128. * f64::EPSILON;

    if tetrahedra.len() >= PARALLEL_TET_THRESHOLD {
        let chunks: Vec<Result<ChunkResult, MeshingError>> = tetrahedra
            .par_chunks(PARALLEL_CHUNK_TETS)
            .map(|slice| {
                prepare_chunk(
                    slice,
                    points,
                    sites,
                    &weights,
                    &site_bvh,
                    &vertex_winners,
                    eps,
                )
            })
            .collect();
        let mut ok_chunks = Vec::with_capacity(chunks.len());
        let mut total_verts = 0usize;
        let mut total_faces = 0usize;
        for chunk in chunks {
            let c = chunk?;
            total_verts += c.verts.len();
            total_faces += c.face_masks.len();
            ok_chunks.push(c);
        }
        let mut cuts = Cuts {
            nodes: FastHashMap::with_capacity_and_hasher(
                total_verts / 2,
                foldhash::fast::RandomState::default(),
            ),
            boundary,
            on_boundary,
            periodic_any,
            vertex_winners,
            candidates: Vec::new(),
            poly: PolyScratch::default(),
            mesh: Partition {
                points: {
                    let mut pts = Vec::with_capacity(points.len() + total_verts / 4);
                    pts.extend_from_slice(points);
                    pts
                },
                tetrahedra: Vec::with_capacity(tetrahedra.len() + total_faces),
                regions: Vec::with_capacity(tetrahedra.len() + total_faces),
                surface: Vec::with_capacity(surface.len()),
                surface_parents: Vec::with_capacity(surface.len()),
                sites: sites.to_vec(),
                weights,
                site_bvh,
                periodic,
                bounds,
                eps,
            },
        };
        for chunk in ok_chunks {
            cuts.emit_chunk(chunk)?;
        }
        cuts.mesh.check()?;
        return Ok(cuts.mesh);
    }

    let mut cuts = Cuts {
        nodes: FastHashMap::default(),
        boundary,
        on_boundary,
        periodic_any,
        vertex_winners,
        candidates: Vec::with_capacity(16),
        poly: PolyScratch::default(),
        mesh: Partition {
            points: points.to_vec(),
            tetrahedra: Vec::with_capacity(tetrahedra.len()),
            regions: Vec::with_capacity(tetrahedra.len()),
            surface: Vec::with_capacity(surface.len()),
            surface_parents: Vec::with_capacity(surface.len()),
            sites: sites.to_vec(),
            weights,
            site_bvh,
            periodic,
            bounds,
            eps,
        },
    };
    for &tet in tetrahedra {
        cuts.cut(tet)?;
    }
    cuts.mesh.check()?;
    Ok(cuts.mesh)
}

impl Partition {
    /// Validate the final cap triangulation and return low-to-high node IDs.
    pub fn periodic_pairs(&self) -> Result<[Vec<[usize; 2]>; 3], MeshingError> {
        crate::implicit::periodic_pairs(&self.points, &self.surface, self.bounds, self.periodic)
            .map_err(MeshingError::GenerationFailed)
    }

    fn check(&self) -> Result<(), MeshingError> {
        // Power differences are affine. Testing the four vertices certifies
        // containment throughout a linear element, including after relocation.
        let minima: Vec<f64> = if self.points.len() >= PARALLEL_POINT_THRESHOLD {
            self.points
                .par_iter()
                .map(|&p| self.site_bvh.min_power(p))
                .collect()
        } else {
            self.points
                .iter()
                .map(|&p| self.site_bvh.min_power(p))
                .collect()
        };
        let eps4 = 4. * self.eps;
        if self.tetrahedra.len() >= PARALLEL_TET_THRESHOLD {
            const ERR_VOL: u8 = 1;
            const ERR_CROSS: u8 = 2;
            let flags =
                self.tetrahedra
                    .par_iter()
                    .zip(self.regions.par_iter())
                    .fold(
                        || 0u8,
                        |mut acc, (t, &owner)| {
                            let volume6 = determinant(t.map(|i| self.points[i]));
                            if !volume6.is_finite() || volume6 <= 0. {
                                acc |= ERR_VOL;
                            } else if t.iter().any(|&i| {
                                self.power(owner as usize, self.points[i]) > minima[i] + eps4
                            }) {
                                acc |= ERR_CROSS;
                            }
                            acc
                        },
                    )
                    .reduce(|| 0u8, |a, b| a | b);
            if flags & ERR_VOL != 0 {
                return Err(failed("nonpositive or nonfinite partition volume"));
            }
            if flags & ERR_CROSS != 0 {
                return Err(failed("tetrahedron crosses a power interface"));
            }
        } else {
            for (t, &owner) in self.tetrahedra.iter().zip(&self.regions) {
                let volume6 = determinant(t.map(|i| self.points[i]));
                if !volume6.is_finite() || volume6 <= 0. {
                    return Err(failed("nonpositive or nonfinite partition volume"));
                }
                if t.iter()
                    .any(|&i| self.power(owner as usize, self.points[i]) > minima[i] + eps4)
                {
                    return Err(failed("tetrahedron crosses a power interface"));
                }
            }
        }
        verify_boundary(self.points.len(), &self.tetrahedra, &self.surface)
            .map_err(|msg| failed(msg.unwrap_or("unmatched face in power partition")))?;
        Ok(())
    }
}

/// Linear-time bucketed verification equivalent to `crate::boundary(tets)` plus
/// `skin(&exterior) == skin(surface)`. Returns `Err(Some(msg))` for orientation
/// or nonmanifold errors, and `Err(None)` for unmatched exterior surface faces.
fn verify_boundary(
    n_points: usize,
    tets: &[Tet],
    surface: &[Face],
) -> Result<(), Option<&'static str>> {
    if n_points > (1usize << 31) {
        let exterior = crate::boundary(tets).map_err(|msg| {
            if msg.contains("orientation") {
                Some("inconsistent orientation across a shared face")
            } else {
                Some("nonmanifold tetrahedral face")
            }
        })?;
        if skin(&exterior) != skin(surface) {
            return Err(None);
        }
        return Ok(());
    }

    let mut tet_offsets = vec![0usize; n_points + 1];
    for t in tets {
        for f in crate::tet_faces(t) {
            let a = f[0].min(f[1]).min(f[2]);
            tet_offsets[a + 1] += 1;
        }
    }
    for i in 1..=n_points {
        tet_offsets[i] += tet_offsets[i - 1];
    }
    let mut tet_cursors = tet_offsets[..n_points].to_vec();
    let mut tet_data = vec![0u64; tet_offsets[n_points]];
    for t in tets {
        for f in crate::tet_faces(t) {
            let parity = ((f[0] > f[1]) as u64 + (f[0] > f[2]) as u64 + (f[1] > f[2]) as u64) & 1;
            let [a, b, c] = crate::face_key(f);
            let pos = tet_cursors[a];
            tet_data[pos] = ((b as u64) << 33) | ((c as u64) << 1) | parity;
            tet_cursors[a] = pos + 1;
        }
    }

    let mut surf_offsets = vec![0usize; n_points + 1];
    let mut surf_oob = false;
    for &f in surface {
        if f[0] >= n_points || f[1] >= n_points || f[2] >= n_points {
            surf_oob = true;
            continue;
        }
        let a = f[0].min(f[1]).min(f[2]);
        surf_offsets[a + 1] += 1;
    }
    for i in 1..=n_points {
        surf_offsets[i] += surf_offsets[i - 1];
    }
    let mut surf_cursors = surf_offsets[..n_points].to_vec();
    let mut surf_data = vec![0u64; surf_offsets[n_points]];
    for &f in surface {
        if f[0] >= n_points || f[1] >= n_points || f[2] >= n_points {
            continue;
        }
        let [a, b, c] = crate::face_key(f);
        let pos = surf_cursors[a];
        surf_data[pos] = ((b as u64) << 32) | (c as u64);
        surf_cursors[a] = pos + 1;
    }

    const ERR_ORIENT: u8 = 1;
    const ERR_NONMANIFOLD: u8 = 2;
    const ERR_UNMATCHED: u8 = 4;

    let check_range = |start: usize, end: usize| -> u8 {
        let mut flags = 0u8;
        let mut tb: Vec<u64> = Vec::with_capacity(64);
        let mut sb: Vec<u64> = Vec::with_capacity(16);
        for a in start..end {
            let t0 = tet_offsets[a];
            let t1 = tet_offsets[a + 1];
            let s0 = surf_offsets[a];
            let s1 = surf_offsets[a + 1];
            if t0 == t1 && s0 == s1 {
                continue;
            }
            tb.clear();
            tb.extend_from_slice(&tet_data[t0..t1]);
            if tb.len() > 1 {
                tb.sort_unstable();
            }
            sb.clear();
            sb.extend_from_slice(&surf_data[s0..s1]);
            if sb.len() > 1 {
                sb.sort_unstable();
            }
            let mut si = 0usize;
            let mut i = 0usize;
            while i < tb.len() {
                let key = tb[i] >> 1;
                let mut j = i + 1;
                while j < tb.len() && (tb[j] >> 1) == key {
                    j += 1;
                }
                match j - i {
                    1 => {
                        if si < sb.len() && sb[si] == key {
                            si += 1;
                        } else {
                            flags |= ERR_UNMATCHED;
                        }
                    }
                    2 => {
                        if (tb[i] & 1) == (tb[i + 1] & 1) {
                            flags |= ERR_ORIENT;
                        }
                    }
                    _ => {
                        flags |= ERR_NONMANIFOLD;
                    }
                }
                i = j;
            }
            if si != sb.len() {
                flags |= ERR_UNMATCHED;
            }
        }
        flags
    };

    let flags = if tets.len() >= PARALLEL_TET_THRESHOLD && n_points >= 512 {
        let bucket_chunk = 256usize;
        let n_chunks = n_points.div_ceil(bucket_chunk);
        (0..n_chunks)
            .into_par_iter()
            .map(|ci| {
                let start = ci * bucket_chunk;
                let end = (start + bucket_chunk).min(n_points);
                check_range(start, end)
            })
            .reduce(|| 0u8, |a, b| a | b)
    } else {
        check_range(0, n_points)
    };

    if flags & ERR_ORIENT != 0 {
        return Err(Some("inconsistent orientation across a shared face"));
    }
    if flags & ERR_NONMANIFOLD != 0 {
        return Err(Some("nonmanifold tetrahedral face"));
    }
    if flags & ERR_UNMATCHED != 0 || surf_oob {
        return Err(None);
    }
    Ok(())
}

fn skin(faces: &[Face]) -> Vec<Face> {
    let mut keys: Vec<_> = faces.iter().copied().map(crate::face_key).collect();
    keys.sort_unstable();
    keys
}
