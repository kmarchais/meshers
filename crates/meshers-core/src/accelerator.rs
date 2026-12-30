//! Experimental optimizer adapter contract. No device dependencies in the core.
//! Factories create an engine per immutable-topology optimization stage. Engines
//! return one displacement per group in color order. Groups in a color have no
//! shared tetrahedra. Implementations with device acceptance must perform the
//! same float64 geometry, inversion and quality checks as CPU acceptance before
//! returning displacements. They are trusted numerical extensions, not a safe
//! way to accept arbitrary unvalidated vertex moves.
use crate::{Mesh, Point};

/// Member node indices, incident tetrahedra, and incident implicit-boundary faces.
pub type Group = (Vec<usize>, Vec<usize>, Vec<[usize; 3]>);

pub trait Factory {
    fn create(
        &self,
        mesh: &Mesh,
        groups: &[Group],
        incident: &[Vec<usize>],
        node_group: &[usize],
    ) -> Result<Box<dyn Optimizer>, String>;
}

pub trait Optimizer {
    fn device_acceptance(&self) -> bool {
        false
    }
    fn proposals(
        &mut self,
        mesh: &Mesh,
        color: &[usize],
        threshold: f64,
        h: f64,
        weight: f64,
        pass: usize,
    ) -> Result<Vec<Point>, String>;
    fn synchronize_updates(&mut self, mesh: &Mesh, nodes: &[usize]) -> Result<(), String>;
}

/// Optional search for a unit-periodic, negative-level spline. Each call
/// sees one independent color. The host always applies moves in color order.
pub trait WallSearch: Send {
    /// Trusted implementations repeat the FP64 quality and surface guards on
    /// the device. Ordinary wall callbacks always get full host validation.
    fn device_acceptance(&self) -> bool {
        false
    }
    /// Include unlocked, non-wall singletons in the same color. This
    /// requires device acceptance, including the stalled interior search.
    fn interior_fraction(&self) -> f64 {
        0.
    }

    /// Return absolute positions in the order of the requested group indices.
    fn candidates(
        &mut self,
        points: &[Point],
        groups: &[usize],
        h: f64,
        weight: f64,
        pass: usize,
    ) -> Result<Vec<Point>, String>;
}

/// Build immutable incidence data once per optimization stage.
pub trait WallFactory: Sync {
    /// A certificate that the background lattice needs no hidden-gap splits.
    /// False leaves the full host search and all refinement decisions intact.
    fn gaps_clear(
        &self,
        _scale: f64,
        _points: &[Point],
        _cells: [usize; 3],
        _samples: usize,
        _depth: f64,
    ) -> Result<bool, String> {
        Ok(false)
    }

    /// Optional bulk kernels use the same normalized field as the optimizer.
    /// Each row contains endpoint A, endpoint B and their two normalized values.
    fn crossings(&self, _scale: f64, _rows: &[[f64; 8]]) -> Result<Option<Vec<Point>>, String> {
        Ok(None)
    }

    /// Return the matching half-face index, or -1 for exterior faces.
    /// Reject faces with more than two incidents. The host checks pairings.
    fn face_mates(&self, _tets: &[crate::Tet]) -> Result<Option<Vec<i32>>, String> {
        Ok(None)
    }

    /// True only when no wall error or fold can trigger a split.
    fn resolved(
        &self,
        _scale: f64,
        _mesh: &Mesh,
        _tolerance: f64,
        _cosine: f64,
    ) -> Result<bool, String> {
        Ok(false)
    }

    /// Cell-center residuals in x-fastest order for the reverse coverage check.
    fn coverage(&self, _scale: f64, _grid: [usize; 3]) -> Result<Option<Vec<f32>>, String> {
        Ok(None)
    }

    /// Provide the optimizer's actual surface limits to trusted devices.
    fn prepare_vertices(
        &self,
        mesh: &Mesh,
        groups: &[Group],
        scale: f64,
        _tolerance: f64,
        _guard_orientation: bool,
    ) -> Result<Box<dyn WallSearch>, String> {
        self.prepare(mesh, groups, scale)
    }

    fn prepare(
        &self,
        mesh: &Mesh,
        groups: &[Group],
        scale: f64,
    ) -> Result<Box<dyn WallSearch>, String>;
}

/// Visit the shared faces of the final conforming mesh for a component check.
/// Connectivity may have changed since clipping, so match again on the final cells.
pub fn visit_neighbors(
    kernel: &dyn WallFactory,
    cells: &[crate::Tet],
    mut join: impl FnMut(usize, usize),
) -> Result<bool, String> {
    if cells.is_empty()
        || cells.len() >= i32::MAX as usize / 4
        || cells.as_flattened().iter().any(|&v| v >= 1 << 21)
    {
        return Ok(false);
    }
    let Some(mates) = kernel.face_mates(cells)? else {
        return Ok(false);
    };
    crate::visit_faces(cells, &mates, |i, j| {
        if let Some(j) = j {
            join(i / 4, j / 4);
        }
    })?;
    Ok(true)
}
