//! Tetrahedralize a right prism from the closed boundary loops of one planar cap.

use crate::{Mesh, Point, cross, determinant, dot, norm, quality};
use spade::{ConstrainedDelaunayTriangulation, Point2, RefinementParameters, Triangulation};
use std::collections::{HashMap, HashSet};

/// Coordinates are in the same physical units as the requested edge length.
/// Segments form disjoint closed loops, including the boundaries of through-holes.
/// Face tags come from the CAD solid's face map.
pub struct PrismProfile {
    pub origin: Point,
    pub u: Point,
    pub v: Point,
    pub sweep: Point,
    pub xy: Vec<[f64; 2]>,
    pub segments: Vec<[usize; 2]>,
    pub side_tags: Vec<u32>,
    pub cap_tags: [u32; 2],
}

/// Surface triangles use the outward winding and reference the volume mesh's nodes.
pub struct CadMesh {
    pub mesh: Mesh,
    pub boundary_tags: Vec<u32>,
    pub volume: f64,
    pub minimum_mmg_quality: f64,
    pub layers: usize,
}

fn ordered(mut pair: [usize; 2]) -> [usize; 2] {
    pair.sort_unstable();
    pair
}

fn layers_and_orientation(
    origin: Point,
    u: Point,
    v: Point,
    sweep: Point,
    size: f64,
) -> Result<(usize, f64), String> {
    let height = norm(sweep);
    let orientation = dot(cross(u, v), sweep);
    if !(size.is_finite() && size > 0. && height.is_finite() && height > 0.)
        || !origin.iter().all(|a| a.is_finite())
        || !orientation.is_finite()
        || (norm(u) - 1.).abs() > 1e-10
        || (norm(v) - 1.).abs() > 1e-10
        || dot(u, v).abs() > 1e-10
        || dot(u, sweep).abs() > 1e-10 * height
        || dot(v, sweep).abs() > 1e-10 * height
    {
        return Err("expected a finite positive size and an orthonormal right-prism frame".into());
    }
    Ok(((height / size).ceil().max(1.) as usize, orientation))
}

/// Mesh one prismatic solid using constrained Delaunay refinement on the cap.
///
/// # Errors
/// Returns an error for an invalid frame, broken constraints, degenerate cells,
/// or a refinement that exceeds `max_tetrahedra`.
pub fn mesh_prism(
    profile: PrismProfile,
    size: f64,
    max_tetrahedra: usize,
) -> Result<CadMesh, String> {
    let PrismProfile {
        origin,
        u,
        v,
        sweep,
        xy,
        segments,
        side_tags,
        cap_tags,
    } = profile;
    let (layers, orientation) = layers_and_orientation(origin, u, v, sweep, size)?;
    let max_triangles = max_tetrahedra / 3 / layers;
    // Any connected triangulated polygon with B boundary vertices has at least B - 2 triangles.
    if max_triangles == 0 || xy.len().saturating_sub(2) > max_triangles {
        return Err("CAD mesh exceeds max_tetrahedra".into());
    }
    if xy.len() < 3 || segments.len() != xy.len() || side_tags.len() != segments.len() {
        return Err("expected closed CAD boundary loops and one face tag per segment".into());
    }
    let mut tags = HashMap::with_capacity(segments.len());
    let mut degree = vec![0; xy.len()];
    for (&[a, b], tag) in segments.iter().zip(side_tags) {
        if a >= xy.len() || b >= xy.len() || a == b || tags.insert(ordered([a, b]), tag).is_some() {
            return Err("invalid or duplicate CAD boundary segment".into());
        }
        degree[a] += 1;
        degree[b] += 1;
    }
    if degree.iter().any(|&d| d != 2) {
        return Err("CAD boundary loops must be closed and disjoint".into());
    }
    let count = xy.len();
    let vertices = xy.into_iter().map(|[x, y]| Point2::new(x, y)).collect();
    let mut conflict = false;
    let mut cdt =
        ConstrainedDelaunayTriangulation::<_>::try_bulk_load_cdt(vertices, segments, |_| {
            conflict = true
        })
        .map_err(|error| error.to_string())?;
    if conflict || cdt.num_vertices() != count || cdt.num_constraints() != count {
        return Err("CAD boundary segments overlap, cross or coincide".into());
    }
    let refinement = cdt.refine(
        RefinementParameters::new()
            .keep_constraint_edges()
            .exclude_outer_faces(true)
            .with_max_allowed_area(3_f64.sqrt() * 0.25 * size * size)
            .with_max_additional_vertices(max_triangles.saturating_add(1)),
    );
    if !refinement.refinement_complete {
        return Err("CAD profile refinement exceeds max_tetrahedra".into());
    }
    let excluded: HashSet<_> = refinement.excluded_faces.into_iter().collect();
    let triangle_count = cdt.num_inner_faces() - excluded.len();
    if triangle_count == 0 || triangle_count > max_triangles {
        return Err("empty CAD profile or CAD mesh exceeds max_tetrahedra".into());
    }
    // Spade can insert points along the convex hull outside a concave profile.
    // Only vertices incident to a material triangle may enter the solver mesh.
    let mut index = vec![usize::MAX; cdt.num_vertices()];
    let mut base = Vec::new();
    let mut triangles = Vec::with_capacity(triangle_count);
    let mut sides = Vec::with_capacity(count);
    for face in cdt
        .inner_faces()
        .filter(|face| !excluded.contains(&face.fix()))
    {
        let mut ids = face.vertices().map(|vertex| vertex.index());
        if orientation < 0. {
            ids.swap(1, 2);
        }
        let tri = ids.map(|id| {
            if index[id] == usize::MAX {
                let p = cdt
                    .vertex(spade::handles::FixedVertexHandle::from_index(id))
                    .position();
                index[id] = base.len();
                base.push(std::array::from_fn(|i| origin[i] + u[i] * p.x + v[i] * p.y));
            }
            index[id]
        });
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            if let Some(tag) = tags.remove(&ordered([ids[i], ids[j]])) {
                sides.push((tri[i], tri[j], tag));
            }
        }
        triangles.push(tri);
    }
    if !tags.is_empty() {
        return Err("CAD triangulation lost a labeled boundary segment".into());
    }
    sweep_triangles(base, &triangles, &sides, sweep, layers, cap_tags)
}

/// A circular annulus cut from a plane normal to `sweep`. Angles locate the
/// imported CAD seams on the bore and the exterior in the supplied U,V frame.
pub struct Annulus {
    pub center: Point,
    pub u: Point,
    pub v: Point,
    pub sweep: Point,
    pub radii: [f64; 2],
    pub seam_angles: [f64; 2],
    /// Angular resolution required by the chord error on the outer circle.
    pub minimum_sectors: usize,
    pub wall_tags: [u32; 2],
    pub cap_tags: [u32; 2],
}

/// Sweep a triangulated polar grid around a concentric cylindrical bore.
///
/// # Errors
/// Returns an error on an invalid frame, radius, degenerate cell or cell budget.
pub fn mesh_annulus(section: Annulus, size: f64, max_tetrahedra: usize) -> Result<CadMesh, String> {
    let Annulus {
        center,
        u,
        v,
        sweep,
        radii: [inner, outer],
        seam_angles,
        minimum_sectors,
        wall_tags,
        cap_tags,
    } = section;
    let (layers, orientation) = layers_and_orientation(center, u, v, sweep, size)?;
    if !(0. < inner && inner < outer && outer.is_finite() && orientation > 0.)
        || !seam_angles.iter().all(|a| a.is_finite())
    {
        return Err(
            "expected a right-handed annulus frame and 0 < inner radius < outer radius".into(),
        );
    }
    let target = (std::f64::consts::TAU * outer / size).ceil() as usize;
    let sectors = target.max(minimum_sectors).max(3);
    let rings = ((outer - inner) / size).ceil().max(1.) as usize;
    if max_tetrahedra / 6 / layers / rings < sectors {
        return Err("CAD annulus exceeds max_tetrahedra".into());
    }
    let step = std::f64::consts::TAU / sectors as f64;
    // Match the closest angular columns across the two file seams. This keeps both
    // original seam vertices even when the CAD exporter chose different start angles.
    let delta = seam_angles[1] - seam_angles[0];
    let twist = delta - step * (delta / step).round();
    let mut base = Vec::with_capacity((rings + 1) * sectors);
    let mut triangles = Vec::with_capacity(2 * rings * sectors);
    let mut sides = Vec::with_capacity(2 * sectors);
    for i in 0..=rings {
        let t = i as f64 / rings as f64;
        let r = inner + t * (outer - inner);
        for j in 0..sectors {
            let (sin, cos) = (seam_angles[0] + t * twist + j as f64 * step).sin_cos();
            base.push(std::array::from_fn(|axis| {
                center[axis] + r * (cos * u[axis] + sin * v[axis])
            }));
            let a = i * sectors + j;
            let b = i * sectors + (j + 1) % sectors;
            if i < rings {
                triangles.extend([[a, a + sectors, b + sectors], [a, b + sectors, b]]);
            }
            if i == 0 {
                sides.push((b, a, wall_tags[0]));
            }
            if i == rings {
                sides.push((a, b, wall_tags[1]));
            }
        }
    }
    sweep_triangles(base, &triangles, &sides, sweep, layers, cap_tags)
}

fn sweep_triangles(
    base: Vec<Point>,
    triangles: &[[usize; 3]],
    sides: &[(usize, usize, u32)],
    sweep: Point,
    layers: usize,
    cap_tags: [u32; 2],
) -> Result<CadMesh, String> {
    let n = base.len();
    let mut points = Vec::with_capacity(n * (layers + 1));
    for k in 0..=layers {
        let f = k as f64 / layers as f64;
        points.extend(
            base.iter()
                .map(|p| std::array::from_fn(|i| p[i] + f * sweep[i])),
        );
    }
    let mut tets = Vec::with_capacity(triangles.len() * layers * 3);
    let mut surface = Vec::with_capacity(2 * (triangles.len() + sides.len() * layers));
    let mut boundary_tags = Vec::with_capacity(surface.capacity());
    let top = n * layers;
    for &[a, b, c] in triangles {
        surface.extend([[a, c, b], [top + a, top + b, top + c]]);
        boundary_tags.extend(cap_tags);
    }
    // A common ordering selects the same quad diagonal in both incident prisms.
    // Store the oriented stencil once for all layers.
    let mut stencil = Vec::with_capacity(3 * triangles.len());
    for &tri in triangles {
        let mut sorted = tri;
        sorted.sort_unstable();
        let [a, b, c] = sorted;
        let odd = ![(a, b), (b, c), (c, a)].contains(&(tri[0], tri[1]));
        for mut tet in [
            [a, b, c, c + n],
            [a, b, c + n, b + n],
            [a, a + n, b + n, c + n],
        ] {
            if odd {
                tet.swap(0, 1);
            }
            stencil.push(tet);
        }
    }
    let mut volume = 0.;
    let mut minimum_mmg_quality = 1_f64;
    for k in 0..layers {
        let offset = k * n;
        for parent in &stencil {
            let tet = parent.map(|i| i + offset);
            let coords = tet.map(|i| points[i]);
            let det = determinant(coords);
            let q = quality(coords).powf(1.5);
            if !det.is_finite() || det <= 0. || !q.is_finite() || q <= 0. {
                return Err("degenerate CAD tetrahedron on final coordinates".into());
            }
            minimum_mmg_quality = minimum_mmg_quality.min(q);
            volume += det / 6.;
            tets.push(tet);
        }
        for &(i, j, tag) in sides {
            let (a, b) = (offset + i, offset + j);
            let faces = if i < j {
                [[a, b, b + n], [a, b + n, a + n]]
            } else {
                [[a, b, a + n], [b, b + n, a + n]]
            };
            surface.extend(faces);
            boundary_tags.extend([tag; 2]);
        }
    }
    Ok(CadMesh {
        mesh: Mesh {
            points,
            tets,
            surface,
        },
        boundary_tags,
        volume,
        minimum_mmg_quality,
        layers,
    })
}
