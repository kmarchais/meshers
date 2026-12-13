//! Field primitives for particle packings, strut networks and triangle surfaces.
//!
//! Every type here implements [`ScalarField`](crate::implicit::ScalarField) with
//! analytic gradients, so it can be passed to [`crate::implicit::generate`] and to
//! the surface path:
//!
//! - [`ParticleSet`]: spheres and rigid instances of sampled level sets, combined by a
//!   minimum, with a spatial index and optional periodic images. Particles that
//!   share an id form one body.
//! - [`StrutField`]: round segments with optional blending at junctions.
//! - [`TriangleDistance`]: signed distance to a closed triangle surface.
//! - [`label_regions`] and [`interface_faces`]: which particle each tetrahedron
//!   belongs to, and the faces between tetrahedra of different particles, also
//!   across the seams of a periodic mesh.
//!
//! ```
//! use meshers_core::fields::ParticleSetBuilder;
//! use meshers_core::implicit::ScalarField;
//!
//! let mut builder = ParticleSetBuilder::default();
//! builder.add_spheres(&[[0.; 3], [0.8, 0., 0.]], &[0.5, 0.5], None)?;
//! let particles = builder.build()?;
//! // The second sphere holds this point: its id comes back with the value.
//! let (value, id) = particles.nearest([0.9, 0., 0.]);
//! assert!(value < 0. && id == 1);
//! assert_eq!(particles.value([0.9, 0., 0.]), value);
//! # Ok::<(), meshers_core::MeshingError>(())
//! ```
mod mesh_distance;
mod particles;
mod regions;
mod struts;

pub use mesh_distance::TriangleDistance;
pub use particles::{
    GridOrder, GridSamples, NO_PARTICLE, ParticleSet, ParticleSetBuilder, SampledGrid,
};
pub use regions::{InterfaceFace, NO_REGION, interface_faces, label_regions};
pub use struts::StrutField;
