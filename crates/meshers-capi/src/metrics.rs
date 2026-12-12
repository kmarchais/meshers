//! Size, shape and topology of a triangle surface.
use crate::error::{Failure, guard, meshers_status};
use crate::ffi::{self, Versioned};
use crate::mesh::meshers_mesh;
use meshers_core::{Point, cross, dot, norm, sub};
use meshers_io::CellType;
use std::collections::HashMap;
use std::collections::hash_map::Entry;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct meshers_surface_metrics {
    pub struct_size: u32,
    pub points: usize,
    pub triangles: usize,
    pub edge_min: f64,
    pub edge_mean: f64,
    pub edge_max: f64,
    pub quality_min: f64,
    pub quality_p01: f64,
    pub quality_mean: f64,
    pub area: f64,
    pub volume: f64,
    pub boundary_edges: usize,
    pub non_manifold_edges: usize,
    pub components: usize,
    pub euler_characteristic: i64,
    pub closed: u8,
    pub oriented: u8,
}

// SAFETY: `repr(C)`, starts with `struct_size`, and holds integers and floats.
unsafe impl Versioned for meshers_surface_metrics {}

/// Root of a node in a union-find forest, with path halving.
fn root(parents: &mut [u32], mut node: u32) -> u32 {
    while parents[node as usize] != node {
        let above = parents[parents[node as usize] as usize];
        parents[node as usize] = above;
        node = above;
    }
    node
}

pub(crate) fn measure(points: &[Point], triangles: &[u32]) -> meshers_surface_metrics {
    let count = triangles.len() / 3;
    let mut metrics = meshers_surface_metrics {
        struct_size: meshers_surface_metrics::size(),
        points: points.len(),
        triangles: count,
        edge_min: 0.,
        edge_mean: 0.,
        edge_max: 0.,
        quality_min: 0.,
        quality_p01: 0.,
        quality_mean: 0.,
        area: 0.,
        volume: 0.,
        boundary_edges: 0,
        non_manifold_edges: 0,
        components: 0,
        euler_characteristic: 0,
        closed: 0,
        oriented: 0,
    };
    if count == 0 {
        return metrics;
    }
    // Uses of each undirected edge: from its lower node to its higher one, and back.
    let mut edges: HashMap<[u32; 2], [u32; 2]> = HashMap::with_capacity(3 * count / 2 + 1);
    let mut parents: Vec<u32> = (0..points.len() as u32).collect();
    let mut used = vec![false; points.len()];
    let mut qualities = Vec::with_capacity(count);
    let mut area = 0.;
    let mut volume = 0.;
    // Edge lengths are added in triangle order, so the sums do not depend on the
    // iteration order of the map.
    let (mut shortest, mut longest, mut total) = (f64::INFINITY, 0f64, 0.);
    for triangle in triangles.as_chunks::<3>().0 {
        let [a, b, c] = [triangle[0], triangle[1], triangle[2]].map(|node| points[node as usize]);
        let normal = cross(sub(b, a), sub(c, a));
        let triangle_area = 0.5 * norm(normal);
        let squares =
            dot(sub(b, a), sub(b, a)) + dot(sub(c, b), sub(c, b)) + dot(sub(a, c), sub(a, c));
        qualities.push(if squares > 0. {
            4. * 3f64.sqrt() * triangle_area / squares
        } else {
            0.
        });
        area += triangle_area;
        volume += dot(a, cross(b, c)) / 6.;
        for side in 0..3 {
            let (from, to) = (triangle[side], triangle[(side + 1) % 3]);
            let uses = match edges.entry([from.min(to), from.max(to)]) {
                Entry::Occupied(slot) => slot.into_mut(),
                Entry::Vacant(slot) => {
                    let length = norm(sub(points[from as usize], points[to as usize]));
                    shortest = shortest.min(length);
                    longest = longest.max(length);
                    total += length;
                    slot.insert([0; 2])
                }
            };
            uses[usize::from(from > to)] += 1;
            used[from as usize] = true;
            let (first, second) = (root(&mut parents, from), root(&mut parents, to));
            parents[first.max(second) as usize] = first.min(second);
        }
    }
    let mut oriented = true;
    for &[forward, backward] in edges.values() {
        match forward + backward {
            1 => metrics.boundary_edges += 1,
            2 => oriented &= forward == 1,
            _ => {
                metrics.non_manifold_edges += 1;
                oriented = false;
            }
        }
    }
    let nodes = used.iter().filter(|&&node| node).count();
    metrics.components = (0..points.len())
        .filter(|&node| used[node] && parents[node] as usize == node)
        .count();
    metrics.edge_min = shortest;
    metrics.edge_mean = total / edges.len() as f64;
    metrics.edge_max = longest;
    metrics.quality_mean = qualities.iter().sum::<f64>() / count as f64;
    qualities.sort_by(f64::total_cmp);
    metrics.quality_min = qualities[0];
    // The value below which 1 % of the triangles lie.
    metrics.quality_p01 = qualities[(count - 1) / 100];
    metrics.area = area;
    metrics.volume = volume;
    metrics.euler_characteristic = nodes as i64 - edges.len() as i64 + count as i64;
    metrics.closed = u8::from(metrics.boundary_edges == 0 && metrics.non_manifold_edges == 0);
    metrics.oriented = u8::from(oriented);
    metrics
}

/// Measure a triangle mesh.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn meshers_surface_metrics_compute(
    mesh: *const meshers_mesh,
    out: *mut meshers_surface_metrics,
) -> meshers_status {
    guard(|| {
        // SAFETY: the caller passes a live mesh handle.
        let mesh = unsafe { ffi::handle(mesh, "mesh") }?;
        if mesh.data.cell_type != CellType::Triangle {
            return Err(Failure::invalid("surface metrics need a triangle mesh"));
        }
        let metrics = measure(&mesh.data.points, &mesh.data.cells);
        // SAFETY: the caller passes a struct that holds the `struct_size` bytes
        // it wrote there.
        unsafe { ffi::write_sized(out, metrics, "the metrics") }
    })
}
