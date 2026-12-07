use crate::{Cells, Mesh, Method, Options, Surface};
use meshers_core::cad::{self, Annulus, CadMesh, Meridian, PrismProfile};
use meshers_core::quadratic::{Quadratic, signed_volume};
use serde::Deserialize;
use serde_json::{Map, Value, json};

#[derive(Deserialize)]
struct Prism {
    #[serde(flatten)]
    profile: PrismProfile,
    layers: usize,
    #[serde(default)]
    cylinders: Vec<(u32, [f64; 3], f64)>,
    planar_tags: Option<Vec<u32>>,
    #[serde(default)]
    corner_indices: Vec<usize>,
}

#[derive(Deserialize)]
struct Revolution {
    #[serde(flatten)]
    meridian: Meridian,
    minimum_sectors: usize,
    torus: Option<[f64; 3]>,
    phases: Vec<f64>,
}

fn prism(p: Prism, o: &Options) -> Result<(CadMesh, Option<Quadratic>), String> {
    let sweep = p.profile.sweep;
    let graded = p.planar_tags.is_some();
    let layers = Some(p.layers);
    let mesh = if let Some((tip, growth)) = o
        .reentrant_sizing
        .filter(|(tip, _)| *tip < o.size && !p.corner_indices.is_empty())
    {
        cad::mesh_prism_with_corner_sizing(
            p.profile,
            o.size,
            o.max_tetrahedra,
            layers,
            &p.corner_indices,
            tip,
            growth,
        )?
    } else {
        cad::mesh_prism_with_rim_growth(
            p.profile,
            o.size,
            o.max_tetrahedra,
            layers,
            p.planar_tags.as_deref(),
            o.method == Method::LatticePrism,
            o.rim_growth,
        )?
    };
    let quadratic = if o.order == 2 {
        let height = sweep.iter().map(|x| x * x).sum::<f64>().sqrt();
        let q = cad::curve_sweep_cylinders(&mesh, sweep.map(|x| x / height), &p.cylinders, graded)?;
        if q.partially_curved_edges + q.straightened_edges > 0 {
            return Err("Prism projection requires finer spacing for a valid Tet10 mapping".into());
        }
        Some(q)
    } else {
        None
    };
    Ok((mesh, quadratic))
}

fn revolution(r: Revolution, o: &Options) -> Result<(CadMesh, Option<Quadratic>), String> {
    let origin = r.meridian.origin;
    let axis = r.meridian.axis;
    let mesh = cad::mesh_revolution_with_phase(
        r.meridian,
        o.size,
        o.max_tetrahedra,
        r.minimum_sectors,
        &r.phases,
    )?;
    let quadratic = match (o.order, r.torus) {
        (2, Some(params)) => Some(cad::curve_torus(&mesh, origin, axis, params)?),
        (2, None) => Some(cad::curve_sleeve(&mesh, origin, axis)?),
        _ => None,
    };
    Ok((mesh, quadratic))
}

pub(crate) fn generate(data: Value, o: &Options) -> Result<Mesh, String> {
    let mut diagnostics = Map::new();
    let (linear, quadratic) = match o.method {
        Method::Annular => {
            let section: Annulus = serde_json::from_value(data).map_err(|e| e.to_string())?;
            if o.order == 2 {
                cad::mesh_quadratic_annulus(section, o.size, o.max_tetrahedra)
                    .map(|(m, q)| (m, Some(q)))
            } else {
                cad::mesh_annulus(section, o.size, o.max_tetrahedra).map(|m| (m, None))
            }
        }
        Method::Revolution => {
            revolution(serde_json::from_value(data).map_err(|e| e.to_string())?, o)
        }
        Method::Prism | Method::GradedPrism | Method::LatticePrism => {
            let p: Prism = serde_json::from_value(data).map_err(|e| e.to_string())?;
            if let Some(sizing) = o.reentrant_sizing {
                diagnostics.insert("reentrant_corners".into(), json!(p.corner_indices.len()));
                diagnostics.insert("reentrant_sizing".into(), json!(sizing));
            }
            if let Some(growth) = o.rim_growth {
                diagnostics.insert("rim_growth".into(), json!(growth));
            }
            prism(p, o)
        }
        _ => unreachable!("only swept methods are dispatched here"),
    }
    .map_err(crate::meshing_failed)?;
    let layers = if matches!(o.method, Method::LatticePrism | Method::GradedPrism) {
        "minimum_axial_intervals"
    } else {
        "layers"
    };
    diagnostics.insert(layers.into(), json!(linear.layers));
    diagnostics.insert(
        "minimum_mmg_quality".into(),
        json!(linear.minimum_mmg_quality),
    );
    let (points, cells, surface, volume) = if let Some(q) = quadratic {
        let volume: f64 = q
            .tets
            .iter()
            .map(|t| signed_volume(&t.map(|i| q.points[i])))
            .sum();
        diagnostics.insert("linear_volume".into(), json!(linear.volume));
        diagnostics.insert(
            "minimum_jacobian_ratio".into(),
            json!(q.minimum_jacobian_ratio),
        );
        diagnostics.insert("curved_edges".into(), json!(q.curved_edges));
        diagnostics.insert(
            "partially_curved_edges".into(),
            json!(q.partially_curved_edges),
        );
        diagnostics.insert("straightened_edges".into(), json!(q.straightened_edges));
        (
            q.points,
            Cells::Tet10(q.tets),
            Surface::Tri6(q.surface),
            volume,
        )
    } else {
        (
            linear.mesh.points,
            Cells::Tet4(linear.mesh.tets),
            Surface::Tri3(linear.mesh.surface),
            linear.volume,
        )
    };
    diagnostics.insert("volume".into(), json!(volume));
    Ok(Mesh {
        points,
        cells,
        surface,
        boundary_tags: linear.boundary_tags,
        constraint_masks: None,
        constraint_names: Vec::new(),
        diagnostics,
    })
}
