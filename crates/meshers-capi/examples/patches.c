/* Remesh a box whose faces are tagged patches, as a CAD tessellation gives it, and
 * check that its edges stay sharp: each face keeps its whole area under its tag.
 *
 * Build it against an installed prefix with the CMakeLists.txt next to this file. */
#include <meshers.h>

#include <math.h>
#include <stdio.h>

int main(void) {
    /* The box [0, 2] x [0, 1] x [0, 1], corner x + 2 y + 4 z, two triangles per
     * face wound counter-clockwise seen from outside, face f tagged 10 + f. */
    double points[8][3];
    for (int corner = 0; corner < 8; ++corner) {
        points[corner][0] = 2.0 * (corner & 1);
        points[corner][1] = (corner >> 1) & 1;
        points[corner][2] = corner >> 2;
    }
    const uint32_t triangles[12][3] = {{0, 2, 3}, {0, 3, 1}, {4, 5, 7}, {4, 7, 6},
                                       {0, 1, 5}, {0, 5, 4}, {2, 6, 7}, {2, 7, 3},
                                       {0, 4, 6}, {0, 6, 2}, {1, 3, 7}, {1, 7, 5}};
    uint32_t patches[12];
    for (int t = 0; t < 12; ++t) patches[t] = 10 + t / 2;
    const double face_area[6] = {2.0, 2.0, 2.0, 2.0, 1.0, 1.0};

    meshers_surface_options options;
    meshers_surface_options_init(&options);
    options.max_length = options.min_length = 0.1;
    meshers_mesh *mesh = NULL;
    if (meshers_remesh_patches(&points[0][0], 8, &triangles[0][0], 12, patches, &options, &mesh) !=
        MESHERS_OK) {
        fprintf(stderr, "remesh: %s\n", meshers_last_error());
        return 1;
    }

    double area[6] = {0.0};
    const double *p = meshers_mesh_points(mesh);
    const uint32_t *cells = meshers_mesh_cells(mesh);
    const uint32_t *tags = meshers_mesh_cell_regions(mesh);
    const size_t count = meshers_mesh_cell_count(mesh);
    int failed = 0;
    for (size_t t = 0; t < count; ++t) {
        const double *a = p + 3 * cells[3 * t];
        const double *b = p + 3 * cells[3 * t + 1];
        const double *c = p + 3 * cells[3 * t + 2];
        const double u[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
        const double v[3] = {c[0] - a[0], c[1] - a[1], c[2] - a[2]};
        const double n[3] = {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                             u[0] * v[1] - u[1] * v[0]};
        if (tags[t] < 10 || tags[t] > 15) {
            fprintf(stderr, "triangle %zu has tag %u\n", t, (unsigned)tags[t]);
            failed = 1;
            break;
        }
        area[tags[t] - 10] += 0.5 * sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    }
    for (int f = 0; f < 6 && !failed; ++f) {
        if (fabs(area[f] - face_area[f]) > 1e-9) {
            fprintf(stderr, "face %d has area %.12f, not %.1f\n", f, area[f], face_area[f]);
            failed = 1;
        }
    }
    meshers_diagnostics diagnostics;
    diagnostics.struct_size = sizeof diagnostics;
    if (!failed && meshers_mesh_diagnostics(mesh, &diagnostics) != MESHERS_OK) {
        fprintf(stderr, "diagnostics: %s\n", meshers_last_error());
        failed = 1;
    }
    if (!failed) {
        printf("%zu triangles, volume %.6f, worst quality %.3f\n", count, diagnostics.volume,
               diagnostics.minimum_quality);
        failed = fabs(diagnostics.volume - 2.0) > 1e-9;
    }
    meshers_mesh_free(mesh);
    return failed;
}
