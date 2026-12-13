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
}
