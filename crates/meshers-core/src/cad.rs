//! Tetrahedralize a prism from the closed boundary loops of one planar cap.

mod cap_lattice;
mod cap_quality;
mod graded;

use crate::{Mesh, Point, cross, determinant, dot, norm, squared_edge_sum};
use spade::{ConstrainedDelaunayTriangulation, Point2, RefinementParameters, Triangulation};
use std::collections::{HashMap, HashSet};

/// Coordinates are in the same physical units as the requested edge length.
/// Segments form disjoint closed loops, including the boundaries of through-holes.
/// Face tags come from the CAD solid's face map.
/// The sweep translates the cap along a vector transverse to its plane.
#[derive(serde::Deserialize)]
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

fn sweep_length_and_orientation(
    origin: Point,
    u: Point,
    v: Point,
    sweep: Point,
    size: f64,
    perpendicular: bool,
) -> Result<(f64, f64), String> {
    let length = norm(sweep);
    let orientation = dot(cross(u, v), sweep);
    if !(size.is_finite() && size > 0. && length.is_finite() && length > 0.)
        || !origin.iter().all(|a| a.is_finite())
        || !orientation.is_finite()
        || orientation.abs() <= 1e-10 * length
        || (norm(u) - 1.).abs() > 1e-10
        || (norm(v) - 1.).abs() > 1e-10
        || dot(u, v).abs() > 1e-10
    {
        return Err(
            "expected a finite positive size, orthonormal cap axes and a transverse sweep".into(),
        );
    }
    if perpendicular
        && (dot(u, sweep).abs() > 1e-10 * length || dot(v, sweep).abs() > 1e-10 * length)
    {
        return Err("expected orthogonal sweep axes".into());
    }
    Ok((length, orientation))
}

// Imported caps can straddle a size multiple. Sweep the full CAD height.
fn axial_layers(height: f64, size: f64) -> usize {
    (height / size - (1e-8 / size).min(1e-7)).ceil().max(1.) as usize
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
    mesh_prism_with_layers(profile, size, max_tetrahedra, None)
}

/// Sweep a prism with an optional explicit axial subdivision count.
///
/// # Errors
/// Returns the same errors as [`mesh_prism`], and rejects a zero count.
pub fn mesh_prism_with_layers(
    profile: PrismProfile,
    size: f64,
    max_tetrahedra: usize,
    layers: Option<usize>,
) -> Result<CadMesh, String> {
    mesh_prism_sweep(profile, size, max_tetrahedra, layers, None)
}

/// Sweep a cap with optionally graded column spacing at its boundary.
///
/// # Errors
/// Returns an error for an invalid profile, budget or final cell.
pub fn mesh_prism_sweep(
    profile: PrismProfile,
    size: f64,
    max_tetrahedra: usize,
    layers: Option<usize>,
    graded_walls: Option<&[u32]>,
) -> Result<CadMesh, String> {
    mesh_prism_with_lattice(profile, size, max_tetrahedra, layers, graded_walls, false)
}

/// Mesh a prism with an optional regular grid of interior cap sites.
///
/// # Errors
/// Returns an error for an invalid profile, budget or final cell.
pub fn mesh_prism_with_lattice(
    profile: PrismProfile,
    size: f64,
    max_tetrahedra: usize,
    layers: Option<usize>,
    graded_walls: Option<&[u32]>,
    lattice: bool,
) -> Result<CadMesh, String> {
    mesh_prism_with_rim_growth(
        profile,
        size,
        max_tetrahedra,
        layers,
        graded_walls,
        lattice,
        None,
    )
}

/// Sweep a graded Tet4 lattice with optional local sizing around its curved walls.
///
/// # Errors
/// Returns an error for an invalid profile, growth rate, budget or final cell.
pub fn mesh_prism_with_rim_growth(
    profile: PrismProfile,
    size: f64,
    max_tetrahedra: usize,
    layers: Option<usize>,
    graded_walls: Option<&[u32]>,
    lattice: bool,
    rim_growth: Option<f64>,
) -> Result<CadMesh, String> {
    if rim_growth.is_some_and(|g| !lattice || !g.is_finite() || g <= 0.) {
        return Err("rim_growth requires a lattice and a finite positive growth rate".into());
    }
    mesh_prism_sized(
        profile,
        size,
        max_tetrahedra,
        layers,
        graded_walls,
        lattice,
        rim_growth,
        None,
    )
}

/// Sweep a planar cap with a local size growing linearly away from selected boundary vertices.
///
/// # Errors
/// Returns an error for invalid indices, sizing parameters or the same failures as [`mesh_prism`].
pub fn mesh_prism_with_corner_sizing(
    profile: PrismProfile,
    size: f64,
    max_tetrahedra: usize,
    layers: Option<usize>,
    indices: &[usize],
    tip_size: f64,
    growth: f64,
) -> Result<CadMesh, String> {
    if !(tip_size.is_finite()
        && 0. < tip_size
        && tip_size <= size
        && growth.is_finite()
        && growth > 0.)
    {
        return Err("invalid CAD corner size or growth".into());
    }
    let centers: Vec<_> = indices
        .iter()
        .map(|&i| {
            profile
                .xy
                .get(i)
                .copied()
                .ok_or("invalid CAD corner vertex")
        })
        .collect::<Result<_, _>>()?;
    let refine = |center: Point2<f64>, area: f64| {
        let radius = ((4. * area / 3_f64.sqrt()).sqrt() - tip_size) / growth;
        radius > 0.
            && centers
                .iter()
                .any(|&[x, y]| (x - center.x).hypot(y - center.y) < radius)
    };
    mesh_prism_sized(
        profile,
        size,
        max_tetrahedra,
        layers,
        None,
        false,
        None,
        (tip_size < size && !centers.is_empty()).then_some(&refine),
    )
}

type AreaTest<'a> = &'a dyn Fn(Point2<f64>, f64) -> bool;

#[allow(clippy::too_many_arguments)]
fn mesh_prism_sized(
    profile: PrismProfile,
    size: f64,
    max_tetrahedra: usize,
    layers: Option<usize>,
    graded_walls: Option<&[u32]>,
    lattice: bool,
    rim_growth: Option<f64>,
    corner: Option<AreaTest<'_>>,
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
    let (length, orientation) = sweep_length_and_orientation(origin, u, v, sweep, size, false)?;
    let layers = layers.unwrap_or_else(|| axial_layers(length, size));
    if layers == 0 {
        return Err("axial_layers must be positive".into());
    }
    if lattice && graded_walls.is_none() {
        return Err("a lattice prism requires graded wall tags".into());
    }
    let mut section = triangulate(
        xy,
        segments,
        side_tags,
        size,
        max_tetrahedra / 3 / layers,
        orientation < 0.,
        lattice,
        rim_growth.zip(graded_walls),
        corner,
    )?;
    if graded_walls.is_some() || corner.is_some() {
        cap_quality::improve(&mut section, graded_walls.is_some());
    }
    // Measure cap sites along the rail, in units of one complete sweep.
    // Perpendicular sweeps retain their existing diagonal tie breaks.
    let axis = sweep.map(|d| d / length);
    let (du, dv) = (dot(u, axis), dot(v, axis));
    let offsets = (du.abs().max(dv.abs()) > 1e-10).then(|| {
        let [x0, y0] = section.xy[0];
        section
            .xy
            .iter()
            .map(|[x, y]| ((x - x0) * du + (y - y0) * dv) / length)
            .collect::<Vec<_>>()
    });
    let base = section
        .xy
        .iter()
        .map(|&[x, y]| std::array::from_fn(|i| origin[i] + u[i] * x + v[i] * y))
        .collect();
    if let Some(tags) = graded_walls {
        return graded::sweep(
            &section,
            base,
            sweep,
            layers,
            cap_tags,
            max_tetrahedra,
            tags,
            lattice,
            offsets.as_deref(),
        );
    }
    sweep_triangles(
        base,
        &section.triangles,
        &section.sides,
        sweep,
        layers,
        cap_tags,
        offsets.as_deref(),
    )
}

struct Section {
    xy: Vec<[f64; 2]>,
    triangles: Vec<[usize; 3]>,
    sides: Vec<(usize, usize, u32)>,
}

#[allow(clippy::too_many_arguments)]
fn triangulate(
    xy: Vec<[f64; 2]>,
    segments: Vec<[usize; 2]>,
    side_tags: Vec<u32>,
    size: f64,
    max_triangles: usize,
    reverse: bool,
    lattice: bool,
    rim: Option<(f64, &[u32])>,
    corner: Option<AreaTest<'_>>,
) -> Result<Section, String> {
    // Any connected triangulated polygon with B boundary vertices has at least B - 2 triangles.
    if max_triangles == 0 || xy.len().saturating_sub(2) > max_triangles {
        return Err("CAD mesh exceeds max_tetrahedra".into());
    }
    if xy.len() < 3 || segments.len() != xy.len() || side_tags.len() != segments.len() {
        return Err("expected closed CAD boundary loops and one face tag per segment".into());
    }
    let mut tags = HashMap::with_capacity(segments.len());
    let mut degree = vec![0; xy.len()];
    for (&[a, b], tag) in segments.iter().zip(side_tags.iter().copied()) {
        if a >= xy.len() || b >= xy.len() || a == b || tags.insert(ordered([a, b]), tag).is_some() {
            return Err("invalid or duplicate CAD boundary segment".into());
        }
        degree[a] += 1;
        degree[b] += 1;
    }
    if degree.iter().any(|&d| d != 2) {
        return Err("CAD boundary loops must be closed and disjoint".into());
    }
    let sizing = rim.map(|(growth, planar)| {
        cap_lattice::RimSizing::new(&xy, &segments, &side_tags, planar, size, growth)
    });
    let count = xy.len();
    let seeds = if lattice {
        cap_lattice::seeds(&xy, &segments, size, max_triangles)?
    } else {
        Vec::new()
    };
    let vertex_count = count + seeds.len();
    let vertices = xy
        .into_iter()
        .map(|[x, y]| Point2::new(x, y))
        .chain(seeds)
        .collect();
    let mut conflict = false;
    let mut cdt =
        ConstrainedDelaunayTriangulation::<_>::try_bulk_load_cdt(vertices, segments, |_| {
            conflict = true
        })
        .map_err(|error| error.to_string())?;
    if conflict || cdt.num_vertices() != vertex_count || cdt.num_constraints() != count {
        return Err("CAD boundary segments overlap, cross or coincide".into());
    }
    let excluded = loop {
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
        let triangles = cdt.num_inner_faces() - excluded.len();
        if triangles == 0 || triangles > max_triangles {
            return Err("empty CAD profile or CAD mesh exceeds max_tetrahedra".into());
        }
        if sizing.is_none() && corner.is_none() {
            break excluded;
        }
        let mut sites = Vec::new();
        for face in cdt.inner_faces().filter(|f| !excluded.contains(&f.fix())) {
            let center = face.center();
            if sizing
                .as_ref()
                .is_some_and(|field| field.refine(center, face.area()))
                || corner.is_some_and(|refine| refine(center, face.area()))
            {
                // Inserting a point inside a material face creates two more triangles.
                if sites.len() >= (max_triangles - triangles) / 2 {
                    return Err("CAD profile refinement exceeds max_tetrahedra".into());
                }
                sites.push(center);
            }
        }
        if sites.is_empty() {
            break excluded;
        }
        for site in sites {
            let previous = cdt.num_vertices();
            cdt.insert(site).map_err(|error| error.to_string())?;
            if cdt.num_vertices() == previous {
                return Err("CAD profile refinement reached coordinate precision".into());
            }
        }
    };
    let triangle_count = cdt.num_inner_faces() - excluded.len();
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
        if reverse {
            ids.swap(1, 2);
        }
        let tri = ids.map(|id| {
            if index[id] == usize::MAX {
                let p = cdt
                    .vertex(spade::handles::FixedVertexHandle::from_index(id))
                    .position();
                index[id] = base.len();
                base.push([p.x, p.y]);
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
    Ok(Section {
        xy: base,
        triangles,
        sides,
    })
}

/// A circular annulus cut from a plane normal to `sweep`. Angles locate the
/// imported CAD seams on the bore and the exterior in the supplied U,V frame.
#[derive(serde::Deserialize)]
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
    let grid = annular_grid(section, size, max_tetrahedra)?;
    sweep_triangles(
        grid.base,
        &grid.triangles,
        &grid.sides,
        grid.sweep,
        grid.layers,
        grid.cap_tags,
        None,
    )
}

/// Generate only the annular sweep boundary in first-use node order.
///
/// # Errors
/// Rejects invalid sections, degenerate caps and sweeps exceeding the equivalent
/// volume cell budget of [`mesh_annulus`].
pub fn annulus_surface(
    section: Annulus,
    size: f64,
    max_tetrahedra: usize,
) -> Result<crate::patch_remesh::PatchSurface, String> {
    let grid = annular_grid(section, size, max_tetrahedra)?;
    let n = grid.base.len();
    let mut skin = crate::patch_remesh::PatchSurface::default();
    let mut ids = HashMap::new();
    let mut node = |i: usize| {
        *ids.entry(i).or_insert_with(|| {
            let f = (i / n) as f64 / grid.layers as f64;
            let p = grid.base[i % n];
            skin.points
                .push(std::array::from_fn(|k| p[k] + f * grid.sweep[k]));
            skin.points.len() - 1
        })
    };
    for &tri in &grid.triangles {
        let pair = cap_faces(tri, n * grid.layers);
        skin.triangles.extend(pair.map(|t| t.map(&mut node)));
        skin.patches.extend(grid.cap_tags);
    }
    for k in 0..grid.layers {
        for &(i, j, tag) in &grid.sides {
            let pair = side_faces(i, j, k * n, (k + 1) * n, i < j);
            skin.triangles.extend(pair.map(|t| t.map(&mut node)));
            skin.patches.extend([tag; 2]);
        }
    }
    for (i, face) in skin.triangles.iter().enumerate() {
        let [a, b, c] = face.map(|i| skin.points[i]);
        let normal = cross(crate::sub(b, a), crate::sub(c, a));
        let area = norm(normal);
        let inverted_cap = i < 2 * grid.triangles.len()
            && if i % 2 == 0 {
                dot(normal, grid.sweep) >= 0.
            } else {
                dot(normal, grid.sweep) <= 0.
            };
        if !area.is_finite() || area == 0. || inverted_cap {
            return Err("degenerate CAD annulus triangle".into());
        }
    }
    Ok(skin)
}

struct AnnularGrid {
    base: Vec<Point>,
    triangles: Vec<[usize; 3]>,
    sides: Vec<(usize, usize, u32)>,
    sweep: Point,
    layers: usize,
    cap_tags: [u32; 2],
}

fn annular_grid(section: Annulus, size: f64, max_tetrahedra: usize) -> Result<AnnularGrid, String> {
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
    let (height, orientation) = sweep_length_and_orientation(center, u, v, sweep, size, true)?;
    let layers = axial_layers(height, size);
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
    Ok(AnnularGrid {
        base,
        triangles,
        sides,
        sweep,
        layers,
        cap_tags,
    })
}

/// Generate conforming Tet10 and Tri6 elements on a concentric annulus. Each
/// wall edge uses its original face tag to select the cylinder. Projection
/// preserves the axial coordinate, including on both cap rims.
///
/// # Errors
/// Returns an error when the linear mesh or its curved mapping is invalid.
pub fn mesh_quadratic_annulus(
    section: Annulus,
    size: f64,
    max_tetrahedra: usize,
) -> Result<(CadMesh, crate::quadratic::Quadratic), String> {
    let center = section.center;
    let axis = cross(section.u, section.v);
    let cylinders =
        std::array::from_fn::<_, 2, _>(|i| (section.wall_tags[i], center, section.radii[i]));
    let linear = mesh_annulus(section, size, max_tetrahedra)?;
    let quadratic = curve_cylinders(&linear, axis, &cylinders)?;
    Ok((linear, quadratic))
}

/// Elevate edges on cylindrical prism walls, retaining the midpoint's axial height on rims.
///
/// # Errors
/// Returns an error when the quadratic mapping cannot be certified.
pub fn curve_cylinders(
    linear: &CadMesh,
    axis: Point,
    cylinders: &[(u32, Point, f64)],
) -> Result<crate::quadratic::Quadratic, String> {
    curve_sweep_cylinders(linear, axis, cylinders, false)
}

/// Elevate a cylindrical sweep with layer-major or graded column-major vertices.
///
/// # Errors
/// Returns an error when the quadratic mapping cannot be certified.
pub fn curve_sweep_cylinders(
    linear: &CadMesh,
    axis: Point,
    cylinders: &[(u32, Point, f64)],
    graded: bool,
) -> Result<crate::quadratic::Quadratic, String> {
    let by_tag: HashMap<_, _> = cylinders
        .iter()
        .map(|&(tag, center, radius)| (tag, (center, radius)))
        .collect();
    let layer_width = linear.mesh.points.len() / (linear.layers + 1);
    let mut wall_edges = HashMap::new();
    for (tri, tag) in linear.mesh.surface.iter().zip(&linear.boundary_tags) {
        if let Some(&support) = by_tag.get(tag) {
            for [a, b] in [[0, 1], [1, 2], [2, 0]] {
                let edge @ [lo, hi] = ordered([tri[a], tri[b]]);
                // Column-major neighbors straddling two columns go from top to
                // bottom. Only ascending neighbors belong to a straight rail.
                let rail = if graded {
                    hi - lo == 1
                        && dot(
                            crate::sub(linear.mesh.points[hi], linear.mesh.points[lo]),
                            axis,
                        ) > 0.
                } else {
                    hi - lo == layer_width
                };
                if !rail {
                    wall_edges.insert(edge, support);
                }
            }
        }
    }
    let project = |edge, midpoint| {
        let (center, radius) = *wall_edges.get(&edge)?;
        let offset = crate::sub(midpoint, center);
        let height = dot(offset, axis);
        let spoke: Point = std::array::from_fn(|i| offset[i] - height * axis[i]);
        let length = norm(spoke);
        if (radius - length).abs() <= 16. * f64::EPSILON * radius {
            return None;
        }
        let correction = (radius - length) / length;
        Some(std::array::from_fn(|i| midpoint[i] + correction * spoke[i]))
    };
    crate::quadratic::elevate_with(&linear.mesh, project, |edge, _| edge, || Ok(()))
}

/// Elevate a full ring torus with a single tagged wall. Project boundary edges
/// in the meridian plane shared by the edge midpoint and rotation axis.
///
/// # Errors
/// Returns an error for an invalid torus or curved mapping.
pub fn curve_torus(
    linear: &CadMesh,
    origin: Point,
    axis: Point,
    [major, height, minor]: [f64; 3],
) -> Result<crate::quadratic::Quadratic, String> {
    if !(major > minor && minor > 0. && major.is_finite() && height.is_finite())
        || linear.boundary_tags.iter().any(|&tag| tag != 1)
    {
        return Err("Expected one tagged ring-torus wall".into());
    }
    curve_boundary(linear, |_, midpoint| {
        let offset = crate::sub(midpoint, origin);
        let z = dot(offset, axis);
        let spoke: Point = std::array::from_fn(|i| offset[i] - z * axis[i]);
        let rho = norm(spoke);
        let dz = z - height;
        let dr = rho - major;
        let correction = minor / dr.hypot(dz) - 1.;
        Some(std::array::from_fn(|i| {
            midpoint[i] + correction * (dr * spoke[i] / rho + dz * axis[i])
        }))
    })
}

/// Elevate a sleeve already verified to have straight meridian segments.
///
/// # Errors
/// Returns an error if full boundary projection would invalidate a Tet10.
pub fn curve_sleeve(
    linear: &CadMesh,
    origin: Point,
    axis: Point,
) -> Result<crate::quadratic::Quadratic, String> {
    let spoke = |p| {
        let v = crate::sub(p, origin);
        let z = dot(v, axis);
        std::array::from_fn(|i| v[i] - z * axis[i])
    };
    let q = curve_boundary(linear, |[a, b], midpoint| {
        // The midpoint in (radius, height) lies on the same straight generator.
        // On circular rims both endpoints have identical radius and height.
        let radius = (norm(spoke(linear.mesh.points[a])) + norm(spoke(linear.mesh.points[b]))) / 2.;
        let direction = spoke(midpoint);
        let length = norm(direction);
        if (radius - length).abs() <= 16. * f64::EPSILON * radius {
            return None;
        }
        let correction = (radius - length) / length;
        Some(std::array::from_fn(|i| {
            midpoint[i] + correction * direction[i]
        }))
    })?;
    if q.partially_curved_edges + q.straightened_edges > 0 {
        return Err(
            "Sleeve projection requires finer angular spacing for a valid Tet10 mapping".into(),
        );
    }
    Ok(q)
}

fn curve_boundary(
    linear: &CadMesh,
    target: impl Fn([usize; 2], Point) -> Option<Point>,
) -> Result<crate::quadratic::Quadratic, String> {
    let edges: HashSet<_> = linear
        .mesh
        .surface
        .iter()
        .flat_map(|&[a, b, c]| [[a, b], [b, c], [c, a]].map(ordered))
        .collect();
    let project = |edge, midpoint| {
        if edges.contains(&edge) {
            target(edge, midpoint)
        } else {
            None
        }
    };
    crate::quadratic::elevate_with(&linear.mesh, project, |edge, _| edge, || Ok(()))
}

/// Positive-radius meridian of a complete solid of revolution. The first
/// coordinate is radial distance and the second is axial distance in millimetres.
#[derive(serde::Deserialize)]
pub struct Meridian {
    pub origin: Point,
    pub axis: Point,
    pub radial: Point,
    pub rz: Vec<[f64; 2]>,
    pub segments: Vec<[usize; 2]>,
    pub side_tags: Vec<u32>,
    pub seam_angles: Vec<f64>,
}

/// Form periodic Tet4 layers around a material section clear of the axis.
///
/// # Errors
/// Rejects degenerate frames, nonpositive radii, invalid meridians, inverted
/// cells, and grids that exceed `max_tetrahedra`.
pub fn mesh_revolution(
    meridian: Meridian,
    size: f64,
    max_tetrahedra: usize,
    minimum_sectors: usize,
) -> Result<CadMesh, String> {
    mesh_revolution_with_phase(meridian, size, max_tetrahedra, minimum_sectors, &[])
}

/// Sweep a uniform angular grid with continuous piecewise linear meridian phase.
/// Input phases follow the sampled meridian vertices. Interior vertices use zero.
///
/// # Errors
/// Returns the same errors as [`mesh_revolution`] and rejects incompatible phase data.
pub fn mesh_revolution_with_phase(
    meridian: Meridian,
    size: f64,
    max_tetrahedra: usize,
    minimum_sectors: usize,
    phases: &[f64],
) -> Result<CadMesh, String> {
    use std::f64::consts::TAU;
    let Meridian {
        origin,
        axis,
        radial,
        rz,
        segments,
        side_tags,
        mut seam_angles,
    } = meridian;
    let tangent = cross(axis, radial);
    // radial × axis = -tangent, so reverse the (radius, z) winding before the sweep.
    sweep_length_and_orientation(origin, radial, axis, tangent, size, true)?;
    if rz.is_empty()
        || rz.iter().any(|p| !p[0].is_finite() || p[0] <= 0.)
        || seam_angles.iter().any(|a| !a.is_finite())
    {
        return Err("a meridian must have positive radii and finite seam angles".into());
    }
    let r_max = rz.iter().map(|p| p[0]).fold(0., f64::max);
    let max_layers = max_tetrahedra / 3 / rz.len().saturating_sub(2).max(1);
    let step = (size / r_max).min(TAU / minimum_sectors.max(3) as f64);
    if TAU / step > max_layers as f64 {
        return Err("CAD revolution exceeds max_tetrahedra".into());
    }
    let mut boundary_phase = HashMap::new();
    if !phases.is_empty() {
        if phases.len() != rz.len() || phases.iter().any(|a| !a.is_finite()) {
            return Err("invalid meridian phase data".into());
        }
        // Constraint vertices survive triangulation exactly.
        boundary_phase.extend(
            rz.iter()
                .zip(phases)
                .map(|(p, &a)| (p.map(f64::to_bits), a.sin_cos())),
        );
        seam_angles.clear();
    }
    for angle in &mut seam_angles {
        *angle = angle.rem_euclid(TAU);
    }
    seam_angles.extend([0., TAU]);
    seam_angles.sort_unstable_by(f64::total_cmp);
    seam_angles.dedup_by(|a, b| (*a - *b).abs() <= 64. * f64::EPSILON);
    // Retain the 2π endpoint if a near-coincident seam sorted immediately before it.
    *seam_angles.last_mut().unwrap() = TAU;
    let mut angles = Vec::new();
    for pair in seam_angles.windows(2) {
        let span = pair[1] - pair[0];
        let count = (span / step).ceil().max(1.) as usize;
        if count > max_layers - angles.len() {
            return Err("CAD seam layers exceed max_tetrahedra".into());
        }
        angles.extend((0..count).map(|k| pair[0] + span * (k as f64 / count as f64)));
    }
    let layers = angles.len();
    let section = triangulate(
        rz,
        segments,
        side_tags,
        size,
        max_tetrahedra / 3 / layers,
        true,
        false,
        None,
        None,
    )?;
    let n = section.xy.len();
    let mut section_phase = Vec::new();
    if !boundary_phase.is_empty() {
        section_phase.resize(n, (0., 1.));
        for &(a, b, _) in &section.sides {
            for i in [a, b] {
                section_phase[i] = *boundary_phase
                    .get(&section.xy[i].map(f64::to_bits))
                    .ok_or("missing phase on a constrained meridian vertex")?;
            }
        }
    }
    let mut points = Vec::with_capacity(n * layers);
    for angle in angles {
        let (sin, cos) = angle.sin_cos();
        let direction: Point = std::array::from_fn(|i| cos * radial[i] + sin * tangent[i]);
        if !section_phase.is_empty() {
            for (&[r, z], &(s, c)) in section.xy.iter().zip(&section_phase) {
                points.push(std::array::from_fn(|i| {
                    origin[i]
                        + z * axis[i]
                        + r * ((cos * c - sin * s) * radial[i] + (sin * c + cos * s) * tangent[i])
                }));
            }
            continue;
        }
        points.extend(
            section
                .xy
                .iter()
                .map(|&[r, z]| std::array::from_fn(|i| origin[i] + r * direction[i] + z * axis[i])),
        );
    }
    connect_layers(
        points,
        n,
        &section.triangles,
        &section.sides,
        layers,
        None,
        None,
    )
}

fn sweep_triangles(
    base: Vec<Point>,
    triangles: &[[usize; 3]],
    sides: &[(usize, usize, u32)],
    sweep: Point,
    layers: usize,
    cap_tags: [u32; 2],
    rail_offsets: Option<&[f64]>,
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
    connect_layers(
        points,
        n,
        triangles,
        sides,
        layers,
        Some(cap_tags),
        rail_offsets,
    )
}

// MMG = (12 / S)^(3/2) * (det / 2), with S the sum of squared edges.
fn sweep_mmg_quality(coords: [Point; 4], det: f64) -> f64 {
    let edges = squared_edge_sum(coords);
    let half_det = det / 2.;
    let denominator = edges * edges.sqrt();
    let ratio = half_det / denominator;
    if denominator.is_normal() && ratio.is_normal() {
        (12. * f64::sqrt(12.)) * ratio
    } else {
        // Extreme coordinates can overflow or underflow the cubic denominator.
        // Preserve the original rounding at the quality rejection boundary.
        (12. * half_det.powf(2. / 3.) / edges).powf(1.5)
    }
}

fn cap_faces([a, b, c]: [usize; 3], top: usize) -> [[usize; 3]; 2] {
    [[a, c, b], [top + a, top + b, top + c]]
}

fn side_faces(
    i: usize,
    j: usize,
    offset: usize,
    next_offset: usize,
    ascending: bool,
) -> [[usize; 3]; 2] {
    let (a, b) = (offset + i, offset + j);
    let (c, d) = (next_offset + i, next_offset + j);
    if ascending {
        [[a, b, d], [a, d, c]]
    } else {
        [[a, b, c], [b, d, c]]
    }
}

/// The two open ends of a straight sweep have cap tags. For a full revolution
/// the last layer references the first meridian's actual nodes.
fn connect_layers(
    points: Vec<Point>,
    n: usize,
    triangles: &[[usize; 3]],
    sides: &[(usize, usize, u32)],
    layers: usize,
    cap_tags: Option<[u32; 2]>,
    rail_offsets: Option<&[f64]>,
) -> Result<CadMesh, String> {
    let mut tets = Vec::with_capacity(triangles.len() * layers * 3);
    let mut surface = Vec::with_capacity(2 * (triangles.len() + sides.len() * layers));
    let mut boundary_tags = Vec::with_capacity(surface.capacity());
    if let Some(tags) = cap_tags {
        let top = n * layers;
        for &tri in triangles {
            surface.extend(cap_faces(tri, top));
            boundary_tags.extend(tags);
        }
    }
    // A common ordering selects the same quad diagonal in both incident prisms.
    // Store the oriented stencil once for all layers.
    // On an oblique sweep the lower end of the shorter diagonal is the
    // cap site furthest along the rail. Use the same order on every strip.
    let order = |a: &usize, b: &usize| match rail_offsets {
        Some(h) => h[*b].total_cmp(&h[*a]).then_with(|| a.cmp(b)),
        None => a.cmp(b),
    };
    let mut stencil = Vec::with_capacity(3 * triangles.len());
    for &tri in triangles {
        let mut sorted = tri;
        sorted.sort_unstable_by(order);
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
        let close_ring = cap_tags.is_none() && k + 1 == layers;
        let next_offset = if close_ring { 0 } else { offset + n };
        for parent in &stencil {
            let tet = parent.map(|i| {
                if close_ring && i >= n {
                    i - n
                } else {
                    i + offset
                }
            });
            let coords = tet.map(|i| points[i]);
            let det = determinant(coords);
            let q = sweep_mmg_quality(coords, det);
            if !det.is_finite() || det <= 0. || !q.is_finite() || q <= 0. {
                return Err("degenerate CAD tetrahedron on final coordinates".into());
            }
            minimum_mmg_quality = minimum_mmg_quality.min(q);
            volume += det / 6.;
            tets.push(tet);
        }
        for &(i, j, tag) in sides {
            surface.extend(side_faces(i, j, offset, next_offset, order(&i, &j).is_lt()));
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

/// Conforming linear multi-solid Tet4 assembly of shared-axis right prisms.
#[derive(Default)]
pub struct PrismAssembly {
    pub points: Vec<Point>,
    pub tetrahedra: Vec<[usize; 4]>,
    pub solid_ids: Vec<u32>,
    pub surface: Vec<[usize; 3]>,
    pub boundary_tags: Vec<u32>,
    pub interfaces: Vec<[usize; 3]>,
    pub interface_solids: Vec<[u32; 2]>,
    pub interface_tags: Vec<[u32; 2]>,
}

fn point_in_segments(p: [f64; 2], segments: &[([f64; 2], [f64; 2])]) -> bool {
    let mut inside = false;
    for &(a, b) in segments {
        if (a[1] > p[1]) != (b[1] > p[1]) {
            let x_int = a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            if p[0] < x_int {
                inside = !inside;
            }
        }
    }
    inside
}

fn proper_intersection(
    a: [f64; 2],
    b: [f64; 2],
    c: [f64; 2],
    d: [f64; 2],
    tol: f64,
) -> Option<[f64; 2]> {
    let r = [b[0] - a[0], b[1] - a[1]];
    let s = [d[0] - c[0], d[1] - c[1]];
    let rxs = r[0] * s[1] - r[1] * s[0];
    let scale = (r[0].hypot(r[1]) * s[0].hypot(s[1])).max(1e-30);
    if rxs.abs() <= 1e-10 * scale {
        return None;
    }
    let qp = [c[0] - a[0], c[1] - a[1]];
    let t = (qp[0] * s[1] - qp[1] * s[0]) / rxs;
    let u = (qp[0] * r[1] - qp[1] * r[0]) / rxs;
    let eps_t = tol / r[0].hypot(r[1]).max(tol);
    let eps_u = tol / s[0].hypot(s[1]).max(tol);
    if t > eps_t && t < 1. - eps_t && u > eps_u && u < 1. - eps_u {
        Some([a[0] + t * r[0], a[1] + t * r[1]])
    } else {
        None
    }
}

/// Mesh two or more right prisms sharing one axial direction into a conforming
/// Tet4 assembly with shared cap and wall interfaces (planar or cylindrical).
///
/// # Errors
/// Rejects non-parallel axes, oblique sweeps, overlapping solids, invalid
/// profiles, or assemblies exceeding `max_tetrahedra`.
pub fn mesh_prism_assembly(
    profiles: Vec<PrismProfile>,
    face_counts: &[usize],
    size: f64,
    max_tetrahedra: usize,
) -> Result<PrismAssembly, String> {
    use std::collections::BTreeMap;
    const TOL: f64 = 1e-5;
    if profiles.len() < 2 || profiles.len() != face_counts.len() {
        return Err("Expected at least two prism solids".into());
    }
    let mut face_offsets = Vec::with_capacity(profiles.len());
    let mut total_faces = 0u32;
    for &count in face_counts {
        face_offsets.push(total_faces);
        let c = u32::try_from(count).map_err(|_| "Too many CAD faces")?;
        total_faces = total_faces.checked_add(c).ok_or("Too many CAD faces")?;
    }

    // Build a right-handed orthonormal frame (u, v, w) with w along the shared sweep axis.
    let (len0, _) = sweep_length_and_orientation(
        profiles[0].origin,
        profiles[0].u,
        profiles[0].v,
        profiles[0].sweep,
        size,
        true,
    )?;
    let origin = profiles[0].origin;
    let w = profiles[0].sweep.map(|x| x / len0);
    let u = profiles[0].u;
    let v = cross(w, u);

    struct Body2D {
        z_lo: f64,
        z_hi: f64,
        x_lo: f64,
        x_hi: f64,
        y_lo: f64,
        y_hi: f64,
        cap_tags: [u32; 2],
        raw_segments: Vec<([f64; 2], [f64; 2], u32)>,
        pip_segments: Vec<([f64; 2], [f64; 2])>,
    }

    let mut bodies = Vec::with_capacity(profiles.len());
    let mut raw_z = Vec::with_capacity(profiles.len() * 2);
    for (p, &count) in profiles.iter().zip(face_counts) {
        if p.segments.len() != p.side_tags.len()
            || p.side_tags
                .iter()
                .chain(&p.cap_tags)
                .any(|&tag| tag == 0 || tag as usize > count)
        {
            return Err("Invalid CAD prism face tags".into());
        }
        let (len, _) = sweep_length_and_orientation(p.origin, p.u, p.v, p.sweep, size, true)?;
        let dir = p.sweep.map(|x| x / len);
        let align = dot(dir, w);
        let lateral = norm(cross(p.sweep, w));
        if align.abs() < 1. - 1e-8 || lateral > TOL {
            return Err("Prism assembly solids must share one parallel sweep axis".into());
        }
        let z0 = dot(crate::sub(p.origin, origin), w);
        let z1 = z0 + len * align;
        let (z_lo, z_hi, cap_tags) = if z0 < z1 {
            (z0, z1, p.cap_tags)
        } else {
            (z1, z0, [p.cap_tags[1], p.cap_tags[0]])
        };
        raw_z.push(z_lo);
        raw_z.push(z_hi);

        let proj: Vec<[f64; 2]> = p
            .xy
            .iter()
            .map(|&[x, y]| {
                let world: Point = std::array::from_fn(|k| p.origin[k] + x * p.u[k] + y * p.v[k]);
                let rel = crate::sub(world, origin);
                if (dot(rel, w) - z0).hypot(lateral) > TOL {
                    return Err("Prism cap exceeds shared sweep axis tolerance");
                }
                Ok([dot(rel, u), dot(rel, v)])
            })
            .collect::<Result<_, _>>()?;
        let mut raw_segments = Vec::with_capacity(p.segments.len());
        let mut pip_segments = Vec::with_capacity(p.segments.len());
        let mut x_lo = f64::INFINITY;
        let mut x_hi = f64::NEG_INFINITY;
        let mut y_lo = f64::INFINITY;
        let mut y_hi = f64::NEG_INFINITY;
        for (&[a, b], &tag) in p.segments.iter().zip(&p.side_tags) {
            if a >= proj.len() || b >= proj.len() || a == b {
                return Err("Invalid CAD prism boundary segment".into());
            }
            let pa = proj[a];
            let pb = proj[b];
            x_lo = x_lo.min(pa[0]).min(pb[0]);
            x_hi = x_hi.max(pa[0]).max(pb[0]);
            y_lo = y_lo.min(pa[1]).min(pb[1]);
            y_hi = y_hi.max(pa[1]).max(pb[1]);
            raw_segments.push((pa, pb, tag));
            pip_segments.push((pa, pb));
        }
        bodies.push(Body2D {
            z_lo,
            z_hi,
            x_lo,
            x_hi,
            y_lo,
            y_hi,
            cap_tags,
            raw_segments,
            pip_segments,
        });
    }

    // Merge axial levels within tolerance.
    raw_z.sort_unstable_by(f64::total_cmp);
    let mut z_levels = Vec::new();
    let mut idx = 0;
    while idx < raw_z.len() {
        let mut end = idx;
        while end + 1 < raw_z.len() && raw_z[end + 1] - raw_z[end] <= TOL {
            end += 1;
        }
        z_levels.push(0.5 * (raw_z[idx] + raw_z[end]));
        idx = end + 1;
    }
    if z_levels.len() < 2 {
        return Err("Expected finite height along the prism assembly axis".into());
    }

    // Merge 2D vertices within TOL using a spatial hash that preserves lowest-index
    // matching, then add proper 2D segment intersections.
    struct PointInterner {
        pts: Vec<[f64; 2]>,
        origin: Option<[f64; 2]>,
        buckets: HashMap<(i64, i64), Vec<usize>, foldhash::fast::RandomState>,
        overflow: Vec<usize>,
    }

    impl PointInterner {
        fn new() -> Self {
            Self {
                pts: Vec::new(),
                origin: None,
                buckets: HashMap::with_hasher(foldhash::fast::RandomState::default()),
                overflow: Vec::new(),
            }
        }

        fn intern(&mut self, pt: [f64; 2]) -> usize {
            const CELL: f64 = 2.0 * TOL;
            let origin = *self.origin.get_or_insert(pt);
            let sx = (pt[0] - origin[0]) / CELL;
            let sy = (pt[1] - origin[1]) / CELL;
            if sx.is_finite() && sy.is_finite() && sx.abs() < 1e14 && sy.abs() < 1e14 {
                let gx = sx.floor() as i64;
                let gy = sy.floor() as i64;
                let mut best = usize::MAX;
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        if let Some(indices) = self.buckets.get(&(gx + dx, gy + dy)) {
                            for &i in indices {
                                if i >= best {
                                    break;
                                }
                                if (self.pts[i][0] - pt[0]).hypot(self.pts[i][1] - pt[1]) <= TOL {
                                    best = i;
                                    break;
                                }
                            }
                        }
                    }
                }
                for &i in &self.overflow {
                    if i >= best {
                        break;
                    }
                    if (self.pts[i][0] - pt[0]).hypot(self.pts[i][1] - pt[1]) <= TOL {
                        best = i;
                        break;
                    }
                }
                if best != usize::MAX {
                    return best;
                }
                let id = self.pts.len();
                self.pts.push(pt);
                self.buckets.entry((gx, gy)).or_default().push(id);
                id
            } else {
                if let Some(i) = self
                    .pts
                    .iter()
                    .position(|q| (q[0] - pt[0]).hypot(q[1] - pt[1]) <= TOL)
                {
                    return i;
                }
                let id = self.pts.len();
                self.pts.push(pt);
                self.overflow.push(id);
                id
            }
        }
    }

    let mut interner = PointInterner::new();
    let mut body_edges: Vec<Vec<(usize, usize, u32)>> = Vec::with_capacity(bodies.len());
    for body in &bodies {
        let mut list = Vec::with_capacity(body.raw_segments.len());
        for &(pa, pb, tag) in &body.raw_segments {
            let ia = interner.intern(pa);
            let ib = interner.intern(pb);
            if ia == ib {
                return Err("Prism boundary segment collapsed within tolerance".into());
            }
            list.push((ia, ib, tag));
        }
        body_edges.push(list);
    }
    let all_raw: Vec<(usize, usize)> = body_edges
        .iter()
        .flat_map(|e| e.iter().map(|&(a, b, _)| (a.min(b), a.max(b))))
        .collect();
    let seg_aabbs: Vec<[f64; 4]> = all_raw
        .iter()
        .map(|&(a, b)| {
            let (pa, pb) = (interner.pts[a], interner.pts[b]);
            [
                pa[0].min(pb[0]),
                pa[0].max(pb[0]),
                pa[1].min(pb[1]),
                pa[1].max(pb[1]),
            ]
        })
        .collect();
    let mut seg_order: Vec<usize> = (0..all_raw.len()).collect();
    seg_order.sort_unstable_by(|&i, &j| {
        seg_aabbs[i][0]
            .total_cmp(&seg_aabbs[j][0])
            .then_with(|| i.cmp(&j))
    });
    let mut extra_pts: Vec<(usize, usize, [f64; 2])> = Vec::new();
    for pos_i in 0..seg_order.len() {
        let i = seg_order[pos_i];
        let [_, x1_i, y0_i, y1_i] = seg_aabbs[i];
        for &j in &seg_order[pos_i + 1..] {
            let [x0_j, _, y0_j, y1_j] = seg_aabbs[j];
            if x0_j > x1_i + TOL {
                break;
            }
            if y1_i < y0_j - TOL || y1_j < y0_i - TOL {
                continue;
            }
            let (p, q) = if i < j { (i, j) } else { (j, i) };
            let (a, b) = all_raw[p];
            let (c, d) = all_raw[q];
            if a == c || a == d || b == c || b == d {
                continue;
            }
            if let Some(pt) = proper_intersection(
                interner.pts[a],
                interner.pts[b],
                interner.pts[c],
                interner.pts[d],
                TOL,
            ) {
                extra_pts.push((p, q, pt));
            }
        }
    }
    extra_pts.sort_unstable_by_key(|&(p, q, _)| (p, q));
    for (_, _, pt) in extra_pts {
        interner.intern(pt);
    }
    let merged_xy = interner.pts;

    // Split every segment at any merged vertex lying in its interior, using
    // axis-sorted AABB filtering to test only nearby vertices.
    let mut xy_by_x: Vec<(f64, f64, usize)> = merged_xy
        .iter()
        .enumerate()
        .map(|(k, &[x, y])| (x, y, k))
        .collect();
    xy_by_x.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.2.cmp(&b.2)));
    let mut xy_by_y: Vec<(f64, f64, usize)> = merged_xy
        .iter()
        .enumerate()
        .map(|(k, &[x, y])| (y, x, k))
        .collect();
    xy_by_y.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.2.cmp(&b.2)));

    let mut solid_side_tags: HashMap<(usize, [usize; 2]), u32, foldhash::fast::RandomState> =
        HashMap::with_hasher(foldhash::fast::RandomState::default());
    let mut unique_segments: Vec<[usize; 2]> = Vec::new();
    let mut seg_seen: HashSet<[usize; 2], foldhash::fast::RandomState> =
        HashSet::with_hasher(foldhash::fast::RandomState::default());
    let mut splits: Vec<(f64, usize)> = Vec::new();
    for (solid_idx, edges) in body_edges.iter().enumerate() {
        for &(a, b, tag) in edges {
            let pa = merged_xy[a];
            let pb = merged_xy[b];
            let d = [pb[0] - pa[0], pb[1] - pa[1]];
            let len2 = d[0] * d[0] + d[1] * d[1];
            let len = len2.sqrt();
            if len <= TOL {
                continue;
            }
            splits.clear();
            splits.push((0.0_f64, a));
            splits.push((1.0_f64, b));
            let x_lo = pa[0].min(pb[0]) - 2.0 * TOL;
            let x_hi = pa[0].max(pb[0]) + 2.0 * TOL;
            let y_lo = pa[1].min(pb[1]) - 2.0 * TOL;
            let y_hi = pa[1].max(pb[1]) + 2.0 * TOL;
            let x_start = xy_by_x.partition_point(|&(x, _, _)| x < x_lo);
            let x_end = xy_by_x.partition_point(|&(x, _, _)| x <= x_hi);
            let y_start = xy_by_y.partition_point(|&(y, _, _)| y < y_lo);
            let y_end = xy_by_y.partition_point(|&(y, _, _)| y <= y_hi);
            let mut try_split = |k: usize, pk: [f64; 2]| {
                if k == a || k == b {
                    return;
                }
                let rel = [pk[0] - pa[0], pk[1] - pa[1]];
                let t = (rel[0] * d[0] + rel[1] * d[1]) / len2;
                if t <= 0. || t >= 1. {
                    return;
                }
                let perp = (rel[0] * d[1] - rel[1] * d[0]).abs() / len;
                if perp <= TOL
                    && (pk[0] - pa[0]).hypot(pk[1] - pa[1]) > TOL
                    && (pk[0] - pb[0]).hypot(pk[1] - pb[1]) > TOL
                {
                    splits.push((t, k));
                }
            };
            if x_end - x_start <= y_end - y_start {
                for &(x, y, k) in &xy_by_x[x_start..x_end] {
                    if y >= y_lo && y <= y_hi {
                        try_split(k, [x, y]);
                    }
                }
            } else {
                for &(y, x, k) in &xy_by_y[y_start..y_end] {
                    if x >= x_lo && x <= x_hi {
                        try_split(k, [x, y]);
                    }
                }
            }
            splits.sort_unstable_by(|x, y| x.0.total_cmp(&y.0));
            for pair in splits.windows(2) {
                let (u0, v0) = (pair[0].1, pair[1].1);
                if u0 == v0 {
                    continue;
                }
                let key = ordered([u0, v0]);
                solid_side_tags.insert((solid_idx, key), tag);
                if seg_seen.insert(key) {
                    unique_segments.push(key);
                }
            }
        }
    }

    // Build shared 2D CDT.
    let vertices: Vec<_> = merged_xy.iter().map(|&[x, y]| Point2::new(x, y)).collect();
    let n_base = vertices.len();
    let mut conflict = false;
    let mut cdt = ConstrainedDelaunayTriangulation::<_>::try_bulk_load_cdt(
        vertices,
        unique_segments.clone(),
        |_| conflict = true,
    )
    .map_err(|e| e.to_string())?;
    if conflict || cdt.num_vertices() != n_base || cdt.num_constraints() != unique_segments.len() {
        return Err("Overlapping or conflicting prism assembly boundary segments".into());
    }
    let slab_layers: Vec<usize> = z_levels
        .windows(2)
        .map(|z| axial_layers(z[1] - z[0], size))
        .collect();
    let total_layers = slab_layers
        .iter()
        .copied()
        .try_fold(0usize, usize::checked_add)
        .ok_or("Assembly exceeds max_tetrahedra")?;
    let max_triangles = max_tetrahedra / 3 / total_layers.max(1);
    if max_triangles == 0 {
        return Err("Assembly exceeds max_tetrahedra".into());
    }
    let refinement = cdt.refine(
        RefinementParameters::new()
            .keep_constraint_edges()
            .exclude_outer_faces(false)
            .with_max_allowed_area(3_f64.sqrt() * 0.25 * size * size)
            .with_max_additional_vertices(max_triangles.saturating_add(1)),
    );
    if !refinement.refinement_complete {
        return Err("Assembly exceeds max_tetrahedra".into());
    }

    let cdt_xy: Vec<[f64; 2]> = (0..cdt.num_vertices())
        .map(|i| {
            let p = cdt
                .vertex(spade::handles::FixedVertexHandle::from_index(i))
                .position();
            [p.x, p.y]
        })
        .collect();
    let cdt_tris: Vec<[usize; 3]> = cdt
        .inner_faces()
        .map(|face| {
            let mut ids = face.vertices().map(|v| v.index());
            let [a, b, c] = ids.map(|i| cdt_xy[i]);
            if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) < 0. {
                ids.swap(1, 2);
            }
            ids
        })
        .collect();

    // Precompute planar body containment per triangle centroid once with AABB quick-reject,
    // then classify every (slab, triangle) against active solids and reject overlaps.
    let mut tri_body_offsets = Vec::with_capacity(cdt_tris.len() + 1);
    let mut tri_bodies = Vec::with_capacity(cdt_tris.len());
    tri_body_offsets.push(0);
    for &tri in &cdt_tris {
        let c2 = [
            (cdt_xy[tri[0]][0] + cdt_xy[tri[1]][0] + cdt_xy[tri[2]][0]) / 3.,
            (cdt_xy[tri[0]][1] + cdt_xy[tri[1]][1] + cdt_xy[tri[2]][1]) / 3.,
        ];
        for (m, body) in bodies.iter().enumerate() {
            if c2[0] >= body.x_lo - TOL
                && c2[0] <= body.x_hi + TOL
                && c2[1] >= body.y_lo - TOL
                && c2[1] <= body.y_hi + TOL
                && point_in_segments(c2, &body.pip_segments)
            {
                tri_bodies.push(m);
            }
        }
        tri_body_offsets.push(tri_bodies.len());
    }

    let n_slabs = slab_layers.len();
    let mut slab_owner: Vec<Vec<Option<usize>>> = vec![vec![None; cdt_tris.len()]; n_slabs];
    let mut solid_cells = vec![0usize; bodies.len()];
    let mut total_tets = 0usize;
    let mut active = vec![false; bodies.len()];
    for s in 0..n_slabs {
        let z_mid = 0.5 * (z_levels[s] + z_levels[s + 1]);
        for (flag, body) in active.iter_mut().zip(&bodies) {
            *flag = z_mid > body.z_lo && z_mid < body.z_hi;
        }
        for ti in 0..cdt_tris.len() {
            let mut owner = None;
            for &m in &tri_bodies[tri_body_offsets[ti]..tri_body_offsets[ti + 1]] {
                if active[m] {
                    if owner.is_some() {
                        return Err("Overlapping assembly solids".into());
                    }
                    owner = Some(m);
                }
            }
            if let Some(m) = owner {
                slab_owner[s][ti] = Some(m);
                let add = 3 * slab_layers[s];
                total_tets = total_tets
                    .checked_add(add)
                    .filter(|&n| n <= max_tetrahedra)
                    .ok_or("Assembly exceeds max_tetrahedra")?;
                solid_cells[m] += add;
            }
        }
    }
    if solid_cells.contains(&0) {
        return Err("meshing failed: An assembly prism solid has no occupied cells".into());
    }

    // Build axial layer heights across all slabs.
    let mut z_planes = Vec::with_capacity(total_layers + 1);
    let mut slab_start_layer = Vec::with_capacity(n_slabs + 1);
    for s in 0..n_slabs {
        slab_start_layer.push(z_planes.len());
        let layers = slab_layers[s];
        for l in 0..layers {
            let f = l as f64 / layers as f64;
            z_planes.push(z_levels[s] + f * (z_levels[s + 1] - z_levels[s]));
        }
    }
    slab_start_layer.push(z_planes.len());
    z_planes.push(*z_levels.last().unwrap());

    let mut result = PrismAssembly::default();
    let mut node_map: HashMap<(usize, usize), usize, foldhash::fast::RandomState> =
        HashMap::with_hasher(foldhash::fast::RandomState::default());
    let mut node_id = |layer: usize, vid: usize, points: &mut Vec<Point>| -> usize {
        *node_map.entry((layer, vid)).or_insert_with(|| {
            let id = points.len();
            let [x, y] = cdt_xy[vid];
            let z = z_planes[layer];
            points.push(std::array::from_fn(|k| {
                origin[k] + x * u[k] + y * v[k] + z * w[k]
            }));
            id
        })
    };

    // Emit positive Tet4 cells and collect per-solid boundary triangles.
    let mut skin: BTreeMap<[usize; 3], (u32, [usize; 3], u32)> = BTreeMap::new();
    let mut emit_face = |face: [usize; 3], solid: u32, tag: u32, result: &mut PrismAssembly| {
        let mut key = face;
        key.sort_unstable();
        if let Some((other, old_face, old_tag)) = skin.remove(&key) {
            if other < solid {
                result.interfaces.push(old_face);
                result.interface_solids.push([other, solid]);
                result.interface_tags.push([old_tag, tag]);
            } else {
                result.interfaces.push(face);
                result.interface_solids.push([solid, other]);
                result.interface_tags.push([tag, old_tag]);
            }
        } else {
            skin.insert(key, (solid, face, tag));
        }
    };

    for s in 0..n_slabs {
        let l0 = slab_start_layer[s];
        let l1 = slab_start_layer[s + 1];
        for (ti, &tri) in cdt_tris.iter().enumerate() {
            let Some(m) = slab_owner[s][ti] else {
                continue;
            };
            let solid = m as u32;
            let mut sorted = tri;
            sorted.sort_unstable();
            let [a, b, c] = sorted;
            let odd = ![(a, b), (b, c), (c, a)].contains(&(tri[0], tri[1]));
            for l in l0..l1 {
                let a0 = node_id(l, a, &mut result.points);
                let b0 = node_id(l, b, &mut result.points);
                let c0 = node_id(l, c, &mut result.points);
                let a1 = node_id(l + 1, a, &mut result.points);
                let b1 = node_id(l + 1, b, &mut result.points);
                let c1 = node_id(l + 1, c, &mut result.points);
                for mut tet in [[a0, b0, c0, c1], [a0, b0, c1, b1], [a0, a1, b1, c1]] {
                    if odd {
                        tet.swap(0, 1);
                    }
                    if determinant(tet.map(|i| result.points[i])) <= 0. {
                        return Err("meshing failed: Degenerate assembly tetrahedron".into());
                    }
                    result.tetrahedra.push(tet);
                    result.solid_ids.push(solid);
                }
            }
            // Bottom cap of solid m in slab s.
            if s == 0 || slab_owner[s - 1][ti] != Some(m) {
                let f = [
                    node_id(l0, tri[0], &mut result.points),
                    node_id(l0, tri[2], &mut result.points),
                    node_id(l0, tri[1], &mut result.points),
                ];
                emit_face(
                    f,
                    solid,
                    face_offsets[m] + bodies[m].cap_tags[0],
                    &mut result,
                );
            }
            // Top cap of solid m in slab s.
            if s + 1 == n_slabs || slab_owner[s + 1][ti] != Some(m) {
                let f = [
                    node_id(l1, tri[0], &mut result.points),
                    node_id(l1, tri[1], &mut result.points),
                    node_id(l1, tri[2], &mut result.points),
                ];
                emit_face(
                    f,
                    solid,
                    face_offsets[m] + bodies[m].cap_tags[1],
                    &mut result,
                );
            }
            // Vertical wall edges of solid m.
            for (ei, ej) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                if let Some(&local_tag) = solid_side_tags.get(&(m, ordered([ei, ej]))) {
                    let tag = face_offsets[m] + local_tag;
                    let asc = ei < ej;
                    for l in l0..l1 {
                        let a0 = node_id(l, ei, &mut result.points);
                        let b0 = node_id(l, ej, &mut result.points);
                        let c0 = node_id(l + 1, ei, &mut result.points);
                        let d0 = node_id(l + 1, ej, &mut result.points);
                        let pair = if asc {
                            [[a0, b0, d0], [a0, d0, c0]]
                        } else {
                            [[a0, b0, c0], [b0, d0, c0]]
                        };
                        for f in pair {
                            emit_face(f, solid, tag, &mut result);
                        }
                    }
                }
            }
        }
    }

    for (_, face, tag) in skin.into_values() {
        result.surface.push(face);
        result.boundary_tags.push(tag);
    }
    let represented: std::collections::HashSet<_> = result
        .boundary_tags
        .iter()
        .chain(result.interface_tags.iter().flatten())
        .copied()
        .collect();
    if represented.len() != total_faces as usize
        || result.interface_solids.iter().any(|ids| ids[0] == ids[1])
    {
        return Err("Invalid or missing prism assembly face labels".into());
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oblique_wall_uses_the_shorter_diagonal_in_either_direction() {
        for dx in [-1., 1.] {
            for walls in [None, Some(&[3, 4, 5][..])] {
                let profile = PrismProfile {
                    origin: [0.; 3],
                    u: [1., 0., 0.],
                    v: [0., 1., 0.],
                    sweep: [dx, 0., 1.],
                    xy: vec![[0., 0.], [4., 0.], [0., 4.]],
                    segments: vec![[0, 1], [1, 2], [2, 0]],
                    side_tags: vec![3, 4, 5],
                    cap_tags: [1, 2],
                };
                let out = mesh_prism_sweep(profile, 5., 3, Some(1), walls).unwrap();
                let (bottom, top) = if dx > 0. { (4., dx) } else { (0., 4. + dx) };
                let mut count = 0;
                for (face, tag) in out.mesh.surface.iter().zip(out.boundary_tags) {
                    if tag == 3 {
                        let points = face.map(|i| out.mesh.points[i]);
                        assert!(
                            points.contains(&[bottom, 0., 0.]) && points.contains(&[top, 0., 1.])
                        );
                        count += 1;
                    }
                }
                assert_eq!(count, 2);
            }
        }
    }

    #[test]
    fn sweep_quality_extreme_scales_and_invalid_cells() {
        for (width, height) in [
            (1e102, 1e102),
            (4e102, 4e102),
            (1e-100, 1e-100),
            (1e100, 1e80),
            (1e-107, 1e-107),
            (1e100, 1e-210),
            (1e100, 1e-222),
            (1e100, 1e-225),
            (1., 0.),
            (1., -1.),
            (1., f64::INFINITY),
            (1., f64::NAN),
        ] {
            let base = vec![[0., 0., 0.], [width, 0., 0.], [0., width, 0.]];
            let out = sweep_triangles(base, &[[0, 1, 2]], &[], [0., 0., height], 1, [1, 2], None);
            let coords = [
                [0., 0., 0.],
                [width, 0., 0.],
                [0., width, 0.],
                [0., width, height],
            ];
            let det = determinant(coords);
            let old = crate::quality(coords).powf(1.5);
            let q = sweep_mmg_quality(coords, det);
            if det > 0. && det.is_finite() && old > 0. && old.is_finite() {
                assert!(
                    (q - old).abs() <= 1e-13 * old,
                    "{width:e} {height:e}: {q:e} vs {old:e}"
                );
                if det.is_normal() && q.is_normal() {
                    // For this right tetrahedron S/w² = 7 + 3(h/w)².
                    let aspect = height / width;
                    let exact = 12. * 3_f64.sqrt() * aspect / (7. + 3. * aspect * aspect).powf(1.5);
                    assert!((q - exact).abs() <= 1e-13 * exact);
                }
                assert!(out.is_ok());
            } else {
                assert!(out.is_err());
            }
        }
    }

    fn sleeve() -> Meridian {
        Meridian {
            origin: [13., -7., 2.],
            axis: [1., 0., 0.],
            radial: [0., 1., 0.],
            rz: vec![[2., 0.], [3., 0.], [3., 1.], [2., 1.]],
            segments: vec![[0, 1], [1, 2], [2, 3], [3, 0]],
            side_tags: vec![1, 2, 3, 4],
            seam_angles: vec![0., std::f64::consts::PI],
        }
    }

    #[test]
    fn revolved_rectangle_has_no_cut_face() {
        let output = mesh_revolution(sleeve(), 10., 144, 24).unwrap();
        assert_eq!(output.layers, 24);
        assert_eq!(output.mesh.points.len(), 96);
        assert_eq!(output.mesh.tets.len(), 144);
        assert_eq!(output.mesh.surface.len(), 192);
        let area = 12. * (std::f64::consts::TAU / 24.).sin() * 5.;
        assert!((output.volume - area).abs() < 1e-12);
        let mut faces = HashMap::<[usize; 3], i32>::new();
        for &[a, b, c, d] in &output.mesh.tets {
            for mut face in [[a, b, c], [a, b, d], [a, c, d], [b, c, d]] {
                face.sort_unstable();
                *faces.entry(face).or_default() += 1;
            }
        }
        for mut face in output.mesh.surface {
            face.sort_unstable();
            assert_eq!(faces.remove(&face), Some(1));
        }
        assert!(faces.values().all(|n| *n == 2));
    }

    #[test]
    fn revolution_rejects_axis_contact_and_over_budget_seams() {
        let mut invalid = sleeve();
        invalid.rz[0][0] = 0.;
        assert!(mesh_revolution(invalid, 1., 5000, 24).is_err());
        let mut extra = sleeve();
        extra.seam_angles.push(0.01);
        assert!(mesh_revolution(extra, 10., 144, 24).is_err());
    }

    #[test]
    #[ignore]
    fn bench_cad_prism_assembly_check() {
        fn fnv_u64(hash: &mut u64, x: u64) {
            *hash ^= x;
            *hash = hash.wrapping_mul(0x100000001b3);
        }
        let make_profiles = || {
            let mut profiles = Vec::new();
            let mut face_counts = Vec::new();
            let gx = 4usize;
            let gy = 4usize;
            for ix in 0..gx {
                for iy in 0..gy {
                    let x0 = ix as f64;
                    let y0 = iy as f64;
                    let z_split = 1.0 + 0.15 * (ix * gy + iy) as f64;
                    // Vary wall subdivisions slightly between neighbors to exercise interning & splitting.
                    let n_sub = if (ix + iy) % 2 == 0 { 4 } else { 3 };
                    let mut xy = Vec::new();
                    let mut segments = Vec::new();
                    let mut side_tags = Vec::new();
                    for s in 0..n_sub {
                        xy.push([x0 + s as f64 / n_sub as f64, y0]);
                        side_tags.push(1);
                    }
                    for s in 0..n_sub {
                        xy.push([x0 + 1.0, y0 + s as f64 / n_sub as f64]);
                        side_tags.push(2);
                    }
                    for s in 0..n_sub {
                        xy.push([x0 + 1.0 - s as f64 / n_sub as f64, y0 + 1.0]);
                        side_tags.push(3);
                    }
                    for s in 0..n_sub {
                        xy.push([x0, y0 + 1.0 - s as f64 / n_sub as f64]);
                        side_tags.push(4);
                    }
                    let nv = xy.len();
                    for i in 0..nv {
                        segments.push([i, (i + 1) % nv]);
                    }
                    profiles.push(PrismProfile {
                        origin: [0., 0., 0.],
                        u: [1., 0., 0.],
                        v: [0., 1., 0.],
                        sweep: [0., 0., z_split],
                        xy: xy.clone(),
                        segments: segments.clone(),
                        side_tags: side_tags.clone(),
                        cap_tags: [5, 6],
                    });
                    face_counts.push(6);
                    profiles.push(PrismProfile {
                        origin: [0., 0., z_split],
                        u: [1., 0., 0.],
                        v: [0., 1., 0.],
                        sweep: [0., 0., 4.0 - z_split],
                        xy,
                        segments,
                        side_tags,
                        cap_tags: [5, 6],
                    });
                    face_counts.push(6);
                }
            }
            (profiles, face_counts)
        };
        let mut times = Vec::new();
        let mut hash = 0xcbf29ce484222325u64;
        let mut n_pts = 0;
        let mut n_tets = 0;
        let mut n_surf = 0;
        let mut n_if = 0;
        for run in 0..3 {
            let (profiles, face_counts) = make_profiles();
            let start = std::time::Instant::now();
            let asm = mesh_prism_assembly(profiles, &face_counts, 0.22, 300_000).unwrap();
            times.push(start.elapsed().as_secs_f64() * 1000.0);
            if run == 0 {
                n_pts = asm.points.len();
                n_tets = asm.tetrahedra.len();
                n_surf = asm.surface.len();
                n_if = asm.interfaces.len();
                for pt in &asm.points {
                    for x in pt {
                        fnv_u64(&mut hash, x.to_bits());
                    }
                }
                for tet in &asm.tetrahedra {
                    for &v in tet {
                        fnv_u64(&mut hash, v as u64);
                    }
                }
                for &s in &asm.solid_ids {
                    fnv_u64(&mut hash, u64::from(s));
                }
                for f in &asm.surface {
                    for &v in f {
                        fnv_u64(&mut hash, v as u64);
                    }
                }
                for &t in &asm.boundary_tags {
                    fnv_u64(&mut hash, u64::from(t));
                }
                for f in &asm.interfaces {
                    for &v in f {
                        fnv_u64(&mut hash, v as u64);
                    }
                }
                for s in &asm.interface_solids {
                    fnv_u64(&mut hash, u64::from(s[0]));
                    fnv_u64(&mut hash, u64::from(s[1]));
                }
                for t in &asm.interface_tags {
                    fnv_u64(&mut hash, u64::from(t[0]));
                    fnv_u64(&mut hash, u64::from(t[1]));
                }
            }
        }
        times.sort_by(f64::total_cmp);
        println!(
            "BENCH cad_prism_assembly: pts={} tets={} surf={} ifaces={} median_ms={:.3} all_ms={:.3?} hash={:016x}",
            n_pts, n_tets, n_surf, n_if, times[1], times, hash
        );
    }
}
