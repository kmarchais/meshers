---
icon: lucide/group
---

# Particle packings and file export

What should fill the mesh? These sections show the same three overlapping spheres. The colored area is the part you keep.

<div class="study-strip">
  <figure><img src="assets/playground/solid.svg" alt="Three disks forming one connected region"><figcaption><strong>Particles</strong>Merge overlapping volumes into one solid.</figcaption></figure>
  <figure><img src="assets/playground/pores.svg" alt="The same three disks cut out of a filled box"><figcaption><strong>Pores</strong>Keep the space around the particles.</figcaption></figure>
  <figure><img src="assets/playground/regions.svg" alt="Three labeled regions meet on shared faces"><figcaption><strong>Regions</strong>Give each particle an ID to mark internal interfaces.</figcaption></figure>
</div>

Assign each cell to the particle with the lowest field value at its center. Adjacent cells with different IDs share an interface. Give two particles the same ID to remove the interface between them.

[Use the C interface](c-api.md) · [Rust API](api/rust.md)

## C examples

<details markdown="block"><summary>Place spheres, sampled shapes and periodic copies</summary>

```c
const double centers[] = {0.30, 0.5, 0.5, 0.50, 0.5, 0.5, 0.70, 0.5, 0.5};
const double radii[] = {0.2, 0.2, 0.2};
const uint32_t ids[] = {1, 2, 3};

meshers_particles *particles = NULL;
meshers_field *field = NULL;
meshers_particles_create(&particles);
meshers_particles_add_spheres(particles, centers, radii, ids, 3);
meshers_particles_field(particles, &field);
meshers_particles_free(particles); /* the field keeps its own copy */
```

Pass `NULL` for the ids to number the particles in insertion order. Ids may repeat: particles that share an id form one body (a clump), which gets one region and no interface inside it.

A non-spherical shape is a level set sampled on a regular grid in its own frame, negative inside and interpolated trilinearly. Register the grid once with `meshers_particles_add_shape`, then place copies with `meshers_particles_add_instances`: each copy has a rotation matrix (row-major, orthonormal) and a translation, with `world = rotation * local + translation`. Samples are `float` or `double`, with either index running fastest (`MESHERS_GRID_K_FASTEST` or `MESHERS_GRID_I_FASTEST`). The shape must lie strictly inside its grid.

For a periodic box, call `meshers_particles_set_periodic` with the box and one flag per axis. A particle that crosses a periodic face then also acts through its image on the opposite face. Set the same flags in the meshing options to get matching nodes on the two faces.

Evaluation goes through a spatial index, so its cost does not grow with the number of particles. The index looks no further than a distance called the reach. The field is exactly `min(f, reach)`, where `f` is the minimum over all particles: the surface and everything closer to it than the reach are exact, and further away the value is the reach. The reach is the largest bounding radius of a particle.

</details>

<details markdown="block"><summary>Choose a phase or extract the surface</summary>

```c
meshers_volume_options options;
meshers_volume_options_init(&options);
options.cells[0] = options.cells[1] = options.cells[2] = 24;
options.geometry_tolerance = 0.02;

meshers_mesh *solid = NULL;
meshers_generate_volume(field, NULL, &options, &solid);

options.phase = MESHERS_PHASE_OUTSIDE; /* the rest of the box */
meshers_mesh *pores = NULL;
meshers_generate_volume(field, NULL, &options, &pores);
```

Where two particles overlap, their union has a sharp concave crease. The mesh rounds it within `geometry_tolerance`.

`meshers_generate_surface` gives the closed triangle surface of the same solid. Set `min_length` and `max_length` to the same value for uniform triangles, or pass a size field to refine locally.

</details>

<details markdown="block"><summary>Read region IDs and orient interface faces</summary>

```c
meshers_mesh_label_regions(solid, field);
const uint32_t *regions = meshers_mesh_cell_regions(solid);          /* one id per cell */
size_t faces = meshers_mesh_interface_count(solid);
const uint32_t *nodes = meshers_mesh_interface_triangles(solid);     /* 3 per face */
const uint32_t *sides = meshers_mesh_interface_regions(solid);       /* 2 per face */
```

Each cell gets the id of the particle whose field is lowest at the cell centroid. An interface face is a face shared by two cells of different regions. The two sides share their nodes: the mesh is continuous across an interface.

On a periodic mesh, a cell face on one side of a seam and the face on the opposite side, whose nodes the periodic pairs link, are one face. Two particles that meet across the seam therefore get interface faces there too, given by the nodes of the cell in the lower region.

The corners of each interface face are ordered so that its normal points from the first region of the pair into the second.

A mesh of the space between particles gets `MESHERS_NO_ID` in every cell.

</details>

## Write files

`meshers_mesh_write(mesh, path, MESHERS_FORMAT_AUTO)` chooses the format from the extension: `.vtu`, `.inp`, `.dat` or `.tec`. Another extension returns `MESHERS_UNSUPPORTED`; pass `MESHERS_FORMAT_VTU`, `MESHERS_FORMAT_ABAQUS` or `MESHERS_FORMAT_TECPLOT` to choose the format yourself.

| Format | Extension | What is written |
| --- | --- | --- |
| VTK XML unstructured grid | `.vtu` | ASCII; triangles, Tet4 or Tet10; regions as the cell array `region` |
| Abaqus input | `.inp` | `C3D4` or `C3D10`; element sets `REGION_<id>`; node sets and element-based surfaces for each boundary tag and each interface |
| Tecplot ASCII | `.dat`, `.tec` | Triangles or Tet4 in finite-element zones (`F=FEPOINT`), one zone `region_<id>` per region with its own nodes |

From Rust, the crate `meshers-io` provides the same writers. [Format details and limits](https://github.com/kmarchais/meshers/blob/main/crates/meshers-io/README.md)

## Limits

- The particles and the space between them are meshed in separate calls, and the two meshes do not share nodes on the wall.
- Interfaces follow cell faces. They are not cut along the exact surface where two particles meet, so an interface between two overlapping spheres is a staircase of faces near the contact plane, not a flat disc, and its area is not the area of the disc.
- Regions come from the particle fields at cell centroids. A particle smaller than a cell may get no cell.
- A sampled shape is only as accurate as its grid: the trilinear interpolation does not reproduce features smaller than the grid spacing.
- Remeshing a triangle surface rounds creases sharper than the target edge length.
- Periodic node pairs are not written to any file format. Read them with `meshers_mesh_periodic_pairs`.
- The Tecplot writer refuses Tet10 meshes, because the point form has no quadratic tetrahedron. Write Tet10 meshes to VTK or Abaqus.
