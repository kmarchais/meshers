/* meshers.h - C interface of the Meshers library (ABI version 2).
 *
 * Conventions
 * - Every function that can fail returns a meshers_status. MESHERS_OK is zero. On
 *   failure, meshers_last_error() returns a message for the calling thread. The
 *   others cannot fail and return their value directly: the version and
 *   last-error functions, meshers_has_surface_meshing, the *_init and *_free
 *   functions, and the mesh accessors, which return 0 or NULL for a NULL or
 *   misaligned mesh and NULL for an empty array.
 * - No Rust panic crosses this boundary: it is caught and reported as MESHERS_PANIC.
 * - Objects created by the library (meshers_field, meshers_particles, meshers_mesh)
 *   are released with the matching *_free function. *_free(NULL) is a no-op.
 * - Arrays returned by accessors belong to the object and stay valid until it is freed.
 * - Input arrays are copied before the call returns, unless stated otherwise.
 * - Option structs start with struct_size. Call the matching *_init function, which
 *   sets struct_size and the defaults, then change the fields you need. The library
 *   reads only the first struct_size bytes, so a caller built against an older
 *   header keeps working. An *_init function writes the whole struct of the
 *   library it belongs to: check meshers_abi_version() before calling one.
 * - Result structs (meshers_diagnostics, meshers_surface_metrics) also start with
 *   struct_size, set by the caller to sizeof. The library writes at most that many
 *   bytes and, on output, struct_size holds the number of bytes it wrote: smaller
 *   than sizeof when the library is older than the header, and the fields past it
 *   are left untouched.
 * - Coordinates are double, in the caller's units. Nothing is normalised and no
 *   tolerance is absolute: every length option is in the same units as the points.
 * - Connectivity is uint32_t, zero-based. Counts are size_t.
 * - Booleans are uint8_t (0 or 1).
 * - Thread safety: all functions may be called from several threads at once.
 *   A meshers_field or meshers_mesh may be read from several threads. Building a
 *   meshers_particles object is single-threaded.
 */
#ifndef MESHERS_H
#define MESHERS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* The library is built by rustc, which exports the functions itself. */
#if defined(_WIN32) && defined(MESHERS_SHARED)
#  define MESHERS_API __declspec(dllimport)
#else
#  define MESHERS_API
#endif

#define MESHERS_ABI_VERSION 2u

typedef enum meshers_status {
    MESHERS_OK = 0,
    MESHERS_INVALID_ARGUMENT = 1, /* bad pointer, size, option or array content */
    MESHERS_GENERATION_FAILED = 2, /* meshing ran and refused its result */
    MESHERS_CANCELLED = 3,         /* a callback asked to stop */
    MESHERS_IO_ERROR = 4,
    MESHERS_UNSUPPORTED = 5,       /* feature absent from this build, or not implemented */
    MESHERS_PANIC = 6              /* internal error, caught at the boundary */
} meshers_status;

/* ---- Library ----------------------------------------------------------- */

/* ABI version of the loaded library. Compare with MESHERS_ABI_VERSION. */
MESHERS_API uint32_t meshers_abi_version(void);
/* Library version, "major.minor.patch". Static string. */
MESHERS_API const char *meshers_version(void);
/* 1 when the surface functions (generate_surface, remesh_surface) are built in. */
MESHERS_API uint8_t meshers_has_surface_meshing(void);
/* Message of the last failure on this thread. Valid until the next call on this
 * thread. Empty string when there was none. Never NULL. */
MESHERS_API const char *meshers_last_error(void);

/* ---- Monitoring and cancellation --------------------------------------- */

/* Polled during long calls. stage is a short static label. fraction is in [0, 1],
 * or negative when unknown. Return non-zero to cancel: the call then returns
 * MESHERS_CANCELLED. May be called from worker threads, one call at a time.
 * In ABI 2 the fraction is always negative and the stage is one of "volume",
 * "extract", "remesh", "check". The monitor is called at most every 50 ms, and
 * only where the meshing code can stop, so the time between two calls varies. */
typedef int (*meshers_monitor_fn)(void *user, const char *stage, double fraction);

typedef struct meshers_monitor {
    meshers_monitor_fn poll; /* NULL: no monitoring */
    void *user;
} meshers_monitor;

/* ---- Scalar fields ----------------------------------------------------- */

/* A scalar function of space. A solid is where the field is negative. A size
 * field is a positive target edge length. Opaque and immutable once created. */
typedef struct meshers_field meshers_field;

/* Batched evaluation. points holds 3 * count coordinates (x0 y0 z0 x1 ...).
 * Write count values. When gradients is not NULL, write 3 * count components.
 * Return 0 on success, non-zero to abort the meshing call (MESHERS_CANCELLED).
 * count can be one point or a large batch: a whole sampling grid, or for a size
 * field as many points as the mesh has nodes. The function must return
 * normally: no C++ exception and no longjmp may leave it. */
typedef int (*meshers_field_fn)(void *user, size_t count, const double *points,
                                double *values, double *gradients);

typedef struct meshers_callback_field {
    uint32_t struct_size;
    meshers_field_fn evaluate;
    void *user;
    /* 1: evaluate fills gradients when asked. 0: the library differentiates
     * numerically and always passes gradients = NULL. */
    uint8_t has_gradient;
    /* 1: evaluate may run on several threads at once. 0: the library serialises
     * the calls; they can still come from threads other than the caller's. */
    uint8_t thread_safe;
} meshers_callback_field;

MESHERS_API void meshers_callback_field_init(meshers_callback_field *options);
/* The callback and user pointer must stay valid until the field is freed. */
MESHERS_API meshers_status meshers_field_from_callback(const meshers_callback_field *options,
                                                       meshers_field **out);

MESHERS_API void meshers_field_free(meshers_field *field);

/* ---- Particle packings -------------------------------------------------
 * A set of solid particles: spheres, and rigid instances of shapes given as
 * sampled level sets. The field of the set is the minimum of the particle
 * fields, so overlapping particles form one continuous solid. Evaluation cost
 * does not grow with the particle count (spatial index).
 *
 * The index needs a bound on the distance it looks at, the reach. The field is
 * exactly min(f, reach), with f the minimum over all particles: where f is above
 * the reach, the value is the reach, the id is MESHERS_NO_ID and the gradient is
 * zero. The zero level and everything closer to it than the reach are exact.
 * The reach is the largest bounding radius of a particle. */

typedef struct meshers_particles meshers_particles;

/* Id of no particle: a cell outside every particle (meshers_mesh_label_regions). */
#define MESHERS_NO_ID 0xFFFFFFFFu

typedef enum meshers_scalar_type { MESHERS_F32 = 0, MESHERS_F64 = 1 } meshers_scalar_type;

typedef enum meshers_grid_order {
    /* sample (i, j, k) at index (i * ny + j) * nz + k: k runs fastest */
    MESHERS_GRID_K_FASTEST = 0,
    /* sample (i, j, k) at index i + nx * (j + ny * k): i runs fastest */
    MESHERS_GRID_I_FASTEST = 1
} meshers_grid_order;

/* A level set sampled on a regular grid in the shape's local frame, negative
 * inside, interpolated trilinearly. Outside the grid the library extends the
 * field with the distance to the grid box, so it stays positive and continuous
 * there: the shape must lie strictly inside its grid. */
typedef struct meshers_grid {
    uint32_t struct_size;
    const void *values;  /* nx * ny * nz samples */
    uint32_t value_type; /* meshers_scalar_type */
    uint32_t order;      /* meshers_grid_order */
    size_t dims[3];      /* nx, ny, nz: samples per axis, each >= 2 */
    double origin[3];    /* local position of sample (0, 0, 0) */
    double spacing[3];   /* local distance between samples, each > 0 */
} meshers_grid;

MESHERS_API void meshers_grid_init(meshers_grid *grid);

MESHERS_API meshers_status meshers_particles_create(meshers_particles **out);

/* centers: 3 * count. radii: count, each > 0. ids: count, or NULL to number the
 * particles in insertion order across all add calls, so that each is its own
 * body. Ids need not be unique: particles that share an id, in one call or
 * across calls, form one body (a clump), reported by that id. MESHERS_NO_ID is
 * not a valid id. An automatic id (ids NULL) equal to an explicit one joins that
 * body: do not mix the two numberings unless that is meant. */
MESHERS_API meshers_status meshers_particles_add_spheres(meshers_particles *particles,
                                                         const double *centers,
                                                         const double *radii, const uint32_t *ids,
                                                         size_t count);

/* Register a shape. The samples are copied. shape_index identifies it in
 * meshers_particles_add_instances. */
MESHERS_API meshers_status meshers_particles_add_shape(meshers_particles *particles,
                                                       const meshers_grid *grid,
                                                       uint32_t *shape_index);

/* Rigid instances of one shape: world = rotation * local + translation.
 * rotations: 9 * count, row-major, orthonormal. translations: 3 * count.
 * ids: as in meshers_particles_add_spheres; an instance may share its id with
 * spheres and with other instances, which then form one body. */
MESHERS_API meshers_status meshers_particles_add_instances(meshers_particles *particles,
                                                           uint32_t shape_index,
                                                           const double *rotations,
                                                           const double *translations,
                                                           const uint32_t *ids, size_t count);

/* Periodic box: particles crossing a periodic face also act through their image.
 * periodic: one flag per axis. */
MESHERS_API meshers_status meshers_particles_set_periodic(meshers_particles *particles,
                                                          const double bounds_min[3],
                                                          const double bounds_max[3],
                                                          const uint8_t periodic[3]);

/* The field of the set. It keeps its own copy: the builder may be freed or
 * extended afterwards without changing the field. The id the field reports
 * (meshers_mesh_label_regions) is the body id of the
 * particle giving the minimum. Where particles of different bodies give the same
 * value, the lower id wins. */
MESHERS_API meshers_status meshers_particles_field(const meshers_particles *particles,
                                                   meshers_field **out);

MESHERS_API void meshers_particles_free(meshers_particles *particles);

/* ---- Meshes ------------------------------------------------------------ */

typedef struct meshers_mesh meshers_mesh;

typedef enum meshers_cell_type {
    MESHERS_TRIANGLE = 3,
    MESHERS_TET4 = 4,
    /* 10-node tetrahedron, VTK and Abaqus C3D10 node order: 4 corners, then the
     * mid-edge nodes of edges (0,1) (1,2) (0,2) (0,3) (1,3) (2,3). */
    MESHERS_TET10 = 10
} meshers_cell_type;

/* Boundary tags: 0 is the implicit wall, 1 to 6 are the box faces. */
#define MESHERS_TAG_WALL 0u
#define MESHERS_TAG_XMIN 1u
#define MESHERS_TAG_XMAX 2u
#define MESHERS_TAG_YMIN 3u
#define MESHERS_TAG_YMAX 4u
#define MESHERS_TAG_ZMIN 5u
#define MESHERS_TAG_ZMAX 6u

MESHERS_API size_t meshers_mesh_point_count(const meshers_mesh *mesh);
MESHERS_API const double *meshers_mesh_points(const meshers_mesh *mesh); /* 3 * point_count */

MESHERS_API uint32_t meshers_mesh_cell_type(const meshers_mesh *mesh); /* meshers_cell_type */
MESHERS_API size_t meshers_mesh_cell_count(const meshers_mesh *mesh);
MESHERS_API const uint32_t *meshers_mesh_cells(const meshers_mesh *mesh);

/* One region id per cell, or NULL when the mesh has no regions. For a triangle
 * mesh this is the boundary tag of each triangle (MESHERS_TAG_*), or its patch
 * tag after meshers_remesh_patches. For a volume
 * mesh it is set by meshers_mesh_label_regions. */
MESHERS_API const uint32_t *meshers_mesh_cell_regions(const meshers_mesh *mesh);

/* Boundary triangles of a volume mesh, outward oriented, with one tag each.
 * Empty for a triangle mesh. */
MESHERS_API size_t meshers_mesh_boundary_count(const meshers_mesh *mesh);
MESHERS_API const uint32_t *meshers_mesh_boundary_triangles(const meshers_mesh *mesh);
MESHERS_API const uint32_t *meshers_mesh_boundary_tags(const meshers_mesh *mesh);

/* Faces shared by two cells of different regions, after labelling. Each face has
 * 3 corner nodes and 2 region ids (lower id first). The corners are ordered so
 * that the normal (b - a) x (c - a) points from the first region into the
 * second. The nodes are shared by both sides: the mesh is continuous across an
 * interface. */
MESHERS_API size_t meshers_mesh_interface_count(const meshers_mesh *mesh);
MESHERS_API const uint32_t *meshers_mesh_interface_triangles(const meshers_mesh *mesh);
MESHERS_API const uint32_t *meshers_mesh_interface_regions(const meshers_mesh *mesh);

/* Node pairs (2 * count indices) on opposite periodic faces of one axis (0, 1, 2). */
MESHERS_API size_t meshers_mesh_periodic_pair_count(const meshers_mesh *mesh, uint32_t axis);
MESHERS_API const uint32_t *meshers_mesh_periodic_pairs(const meshers_mesh *mesh, uint32_t axis);

typedef struct meshers_diagnostics {
    uint32_t struct_size;
    uint8_t empty;                /* the region holds no material */
    uint8_t adaptation_abandoned; /* the adapted mesh was refused, lattice mesh returned */
    double volume;                /* signed volume of the returned cells */
    double minimum_quality;       /* MMG quality of the worst cell, in [0, 1] */
    double maximum_surface_error;  /* sampled distance, mesh wall to exact wall */
    double maximum_coverage_error; /* sampled distance, exact wall to mesh wall; 0 if not measured */
    size_t defeaturing_moves;
    size_t removed_bridging_elements;
} meshers_diagnostics;

/* out->struct_size must be set by the caller (sizeof); on return it holds the
 * number of bytes written (see the conventions above). For a triangle surface,
 * volume is the enclosed volume, minimum_quality the shape of the worst triangle
 * (as quality_min in meshers_surface_metrics) and maximum_surface_error the
 * sampled distance of the triangles to the exact surface. */
MESHERS_API meshers_status meshers_mesh_diagnostics(const meshers_mesh *mesh,
                                                    meshers_diagnostics *out);

/* Give each cell the id of the particle whose field is lowest at the cell
 * centroid, and build the interface faces. field must come from
 * meshers_particles_field. Particles that share an id are one body: all its
 * cells get one region, and there is no interface face between particles of the
 * same body. Cells outside every particle (a pore mesh) get MESHERS_NO_ID.
 * A mesh generated with MESHERS_PHASE_INSIDE gets a particle in every cell, also
 * where a flat facet leaves the centroid just outside the curved wall. A mesh
 * generated with MESHERS_PHASE_OUTSIDE gets MESHERS_NO_ID everywhere. Interfaces
 * follow cell faces: they are not cut along the exact surface where two particles
 * meet. On a periodic mesh, the two cell faces on either side of a seam (their
 * nodes linked by the periodic pairs) are one face: an interface face on a seam
 * is given by the nodes of the cell in the lower region.
 * The call replaces the region and interface arrays of the mesh: read their
 * accessors again afterwards. Works on MESHERS_TET4 and MESHERS_TET10 meshes
 * (the corners of a cell give its centroid). */
MESHERS_API meshers_status meshers_mesh_label_regions(meshers_mesh *mesh,
                                                      const meshers_field *field);

MESHERS_API void meshers_mesh_free(meshers_mesh *mesh);

/* ---- Volume meshing ---------------------------------------------------- */

typedef enum meshers_phase {
    MESHERS_PHASE_INSIDE = 0,  /* where the field is negative */
    MESHERS_PHASE_OUTSIDE = 1  /* the rest of the box */
} meshers_phase;

typedef struct meshers_volume_options {
    uint32_t struct_size;
    double bounds_min[3];
    double bounds_max[3];
    uint32_t cells[3];         /* background lattice cells per axis, 4 to 128 */
    uint8_t periodic[3];
    uint32_t phase;            /* meshers_phase */
    uint32_t order;            /* 1: MESHERS_TET4, 2: MESHERS_TET10 */
    /* maximum sampled distance to the exact wall. 0: 1 % of the shortest box side */
    double geometry_tolerance;
    double minimum_quality;    /* required MMG quality in [0, 1], 0 disables the gate */
    uint64_t max_tetrahedra;
    uint32_t optimize_passes;
    uint32_t threads;          /* 0: automatic, based on the grid and available CPUs */
    /* Size-driven adaptation. 0: fixed lattice. 1: adapt towards the size field
     * (when given) and the geometry, between min_length and max_length. */
    uint8_t adapt;
    double min_length;         /* 0: library default, geometry_tolerance */
    double max_length;         /* 0: library default, a quarter of the shortest box side */
    double gradation;          /* 0: library default, 0.3 */
    meshers_monitor monitor;
} meshers_volume_options;

/* Defaults: the unit box, 24 cells per axis, MESHERS_PHASE_INSIDE, order 1, no
 * adaptation, all processors, no monitor; tolerance and lengths 0 (see above).
 * The mesh can depend on the number of threads: set it for a repeatable mesh. */
MESHERS_API void meshers_volume_options_init(meshers_volume_options *options);

/* Tetrahedra of the chosen phase inside the box. size may be NULL. */
MESHERS_API meshers_status meshers_generate_volume(const meshers_field *field,
                                                   const meshers_field *size,
                                                   const meshers_volume_options *options,
                                                   meshers_mesh **out);

/* ---- Surface meshing --------------------------------------------------- */

typedef struct meshers_surface_options {
    uint32_t struct_size;
    double bounds_min[3];
    double bounds_max[3];
    uint32_t cells;      /* sampling cells along each axis for the first extraction, 4 to 128 */
    uint8_t remesh;      /* 0: return the extraction. 1: remesh towards the target lengths */
    /* maximum distance between the triangles and the exact surface, enforced when
     * remesh is 1. 0: 1 % of the shortest box side */
    double tolerance;
    double min_length;   /* shortest target edge. 0: half the tolerance */
    /* longest target edge. 0: a quarter of the shortest box side.
     * min_length == max_length: uniform mesh */
    double max_length;
    double gradation;    /* maximum growth of the target length per unit distance. 0: 0.3 */
    uint32_t iterations; /* remeshing passes, at most 100 */
    uint8_t balanced;    /* triangles deviate to both sides of the surface */
    uint8_t fast;        /* collapses and error splits only */
    uint32_t threads;    /* 0: all available */
    meshers_monitor monitor;
    /* meshers_remesh_patches only: angle in degrees between the normals of two
     * triangles of one patch above which their edge is kept sharp too. 0: only
     * the boundaries between patches */
    double feature_angle;
} meshers_surface_options;

/* Defaults: bounds_min = bounds_max = 0 (set them, except for
 * meshers_remesh_surface), 32 cells, remesh 1 in 8 iterations, all processors, no
 * monitor; tolerance, lengths and feature_angle 0 (see above). */
MESHERS_API void meshers_surface_options_init(meshers_surface_options *options);

/* Closed triangle surface of the solid {field < 0} cut by the box. Triangles on
 * the wall carry MESHERS_TAG_WALL, triangles on a box face carry its tag. When
 * size is given it caps the target edge length at each point, within
 * [min_length, max_length]. */
MESHERS_API meshers_status meshers_generate_surface(const meshers_field *field,
                                                    const meshers_field *size,
                                                    const meshers_surface_options *options,
                                                    meshers_mesh **out);

/* Remesh a closed triangle surface towards the target lengths. The surface must
 * face outward: its triangles are counter-clockwise seen from outside. One whose
 * signed volume (sum of a . (b x c) / 6 over its triangles) is not positive
 * returns MESHERS_INVALID_ARGUMENT. In ABI 2 this goes
 * through the signed distance of the input, so creases sharper than the target
 * length are rounded unless they lie on a box face. bounds_min == bounds_max in
 * options means "the bounding box of the input, enlarged by max_length" (by a
 * tenth of its longest side when max_length is 0). The first extraction samples
 * the box on `cells` cells per axis: features thinner than a cell are lost. */
MESHERS_API meshers_status meshers_remesh_surface(const double *points, size_t point_count,
                                                  const uint32_t *triangles,
                                                  size_t triangle_count,
                                                  const meshers_field *size,
                                                  const meshers_surface_options *options,
                                                  meshers_mesh **out);

/* Remesh a triangle surface made of patches, such as the faces of a CAD solid
 * tessellated one by one, keeping the boundaries between patches as sharp edges.
 * patches holds one tag per triangle; NULL puts every triangle in patch 0, which
 * feature_angle can then split along creases. Coincident vertices must be merged,
 * triangles must wind consistently and share each edge at most once; the surface
 * may be open, and its boundary is kept too.
 *
 * A vertex where three patches meet, or where a boundary turns by more than 60
 * degrees, does not move; a vertex on a boundary moves along it; every vertex
 * stays on the input triangles. Of the options, this reads:
 * - max_length: the longest target edge, required;
 * - min_length: the shortest, 0: max_length / 20;
 * - tolerance: 0 keeps every edge near max_length and checks nothing. Positive:
 *   edges shorten where the input curves, and the call fails with
 *   MESHERS_GENERATION_FAILED when the sampled distance between the result and
 *   the input exceeds it, either way;
 * - gradation (0: 0.3), iterations and feature_angle.
 * bounds, cells, remesh, balanced, fast, threads and monitor are ignored: the
 * call runs on one thread and does not call the monitor. Each triangle of the result carries the tag of its patch as its
 * region. In the diagnostics, maximum_surface_error is sampled from the result
 * to the input and maximum_coverage_error from the input to the result; volume is
 * 0 for an open surface. The result winds like the input. */
MESHERS_API meshers_status meshers_remesh_patches(const double *points, size_t point_count,
                                                  const uint32_t *triangles,
                                                  size_t triangle_count,
                                                  const uint32_t *patches,
                                                  const meshers_surface_options *options,
                                                  meshers_mesh **out);

/* ---- Surface metrics --------------------------------------------------- */

typedef struct meshers_surface_metrics {
    uint32_t struct_size;
    size_t points;
    size_t triangles;
    double edge_min, edge_mean, edge_max;
    /* 4 * sqrt(3) * area / (sum of squared edge lengths): 1 for an equilateral triangle */
    double quality_min, quality_p01, quality_mean;
    double area;
    double volume;             /* signed, meaningful when closed and oriented */
    size_t boundary_edges;     /* edges with one triangle */
    size_t non_manifold_edges; /* edges with more than two triangles */
    size_t components;         /* connected shells */
    int64_t euler_characteristic;
    uint8_t closed;
    uint8_t oriented;          /* every interior edge is used once in each direction */
} meshers_surface_metrics;

/* out->struct_size must be set by the caller (sizeof); on return it holds the
 * number of bytes written (see the conventions above). The mesh must be a
 * triangle mesh. */
MESHERS_API meshers_status meshers_surface_metrics_compute(const meshers_mesh *mesh,
                                                           meshers_surface_metrics *out);

/* Tet4 inspection. Inputs are NUL-terminated UTF-8 JSON. The session owns
 * a snapshot and the response (valid until the next call or free). Calls
 * require exclusive access. Failure clears the output pointer. */
typedef struct meshers_session meshers_session;
MESHERS_API meshers_status meshers_session_open(const char *bundle, meshers_session **out);
MESHERS_API meshers_status meshers_session_call(meshers_session *session, uint64_t revision,
                                              const char *request, const char **out);
MESHERS_API void meshers_session_free(meshers_session *session);

/* ---- Files ------------------------------------------------------------- */

typedef enum meshers_format {
    MESHERS_FORMAT_AUTO = 0,    /* from the file extension: .vtu, .inp, .dat or .tec */
    MESHERS_FORMAT_VTU = 1,     /* .vtu, VTK XML unstructured grid; any cell type */
    MESHERS_FORMAT_ABAQUS = 2,  /* .inp; volume cells, element, node and surface sets */
    MESHERS_FORMAT_TECPLOT = 3  /* .dat or .tec, Tecplot ASCII finite-element zones (legacy FEPOINT form); triangles or Tet4 */
} meshers_format;

/* path is UTF-8. Regions, boundary tags and interfaces are written as the sets
 * or tags of the format when it has them. VTU stores each nonempty axis as
 * periodic_x, periodic_y or periodic_z field data in meshers_mesh_periodic_pairs
 * order (two zero-based node IDs per tuple). With MESHERS_FORMAT_AUTO, another
 * extension returns MESHERS_UNSUPPORTED. */
MESHERS_API meshers_status meshers_mesh_write(const meshers_mesh *mesh, const char *path,
                                              uint32_t format);

#ifdef __cplusplus
}
#endif

#endif /* MESHERS_H */
