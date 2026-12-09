/* Mesh a ball given by a callback, check its volume and write it to files.
 *
 * Build it against an installed prefix with the CMakeLists.txt next to this file. */
#include <meshers.h>

#include <math.h>
#include <stdio.h>

typedef struct ball {
    double center[3];
    double radius;
} ball;

/* Signed distance to the ball, with its gradient when asked. */
static int ball_distance(void *user, size_t count, const double *points, double *values,
                         double *gradients) {
    const ball *b = (const ball *)user;
    for (size_t i = 0; i < count; ++i) {
        double offset[3];
        double distance = 0.0;
        for (int k = 0; k < 3; ++k) {
            offset[k] = points[3 * i + k] - b->center[k];
            distance += offset[k] * offset[k];
        }
        distance = sqrt(distance);
        values[i] = distance - b->radius;
        if (gradients != NULL) {
            for (int k = 0; k < 3; ++k) {
                gradients[3 * i + k] = distance > 0.0 ? offset[k] / distance : 0.0;
            }
        }
    }
    return 0;
}

static int report(const char *what) {
    fprintf(stderr, "%s: %s\n", what, meshers_last_error());
    return 1;
}

int main(void) {
    if (meshers_abi_version() != MESHERS_ABI_VERSION) {
        fprintf(stderr, "the library has ABI %u, the header %u\n", (unsigned)meshers_abi_version(),
                (unsigned)MESHERS_ABI_VERSION);
        return 1;
    }
    printf("meshers %s\n", meshers_version());

    ball b = {{0.5, 0.5, 0.5}, 0.3};
    meshers_callback_field description;
    meshers_callback_field_init(&description);
    description.evaluate = ball_distance;
    description.user = &b;
    description.has_gradient = 1;
    description.thread_safe = 1; /* the callback only reads the ball */
    meshers_field *field = NULL;
    if (meshers_field_from_callback(&description, &field) != MESHERS_OK) {
        return report("field");
    }

    meshers_volume_options options;
    meshers_volume_options_init(&options); /* the unit box */
    options.cells[0] = options.cells[1] = options.cells[2] = 16;
    meshers_mesh *mesh = NULL;
    if (meshers_generate_volume(field, NULL, &options, &mesh) != MESHERS_OK) {
        meshers_field_free(field);
        return report("volume");
    }

    meshers_diagnostics diagnostics;
    diagnostics.struct_size = sizeof diagnostics;
    int failed = meshers_mesh_diagnostics(mesh, &diagnostics) != MESHERS_OK;
    if (failed) {
        report("diagnostics");
    } else {
        const double pi = 3.14159265358979323846;
        const double exact = 4.0 / 3.0 * pi * b.radius * b.radius * b.radius;
        printf("%zu nodes, %zu tetrahedra, %zu boundary triangles\n", meshers_mesh_point_count(mesh),
               meshers_mesh_cell_count(mesh), meshers_mesh_boundary_count(mesh));
        printf("volume %.6f (ball %.6f), worst quality %.3f, wall error %.2e\n", diagnostics.volume,
               exact, diagnostics.minimum_quality, diagnostics.maximum_surface_error);
        if (fabs(diagnostics.volume - exact) > 0.06 * exact) {
            fprintf(stderr, "the volume is off by more than 6 %%\n");
            failed = 1;
        }
    }
    if (!failed && meshers_mesh_write(mesh, "sphere.vtu", MESHERS_FORMAT_AUTO) != MESHERS_OK) {
        failed = report("sphere.vtu");
    }
    if (!failed && meshers_mesh_write(mesh, "sphere.inp", MESHERS_FORMAT_AUTO) != MESHERS_OK) {
        failed = report("sphere.inp");
    }

    meshers_mesh_free(mesh);
    meshers_field_free(field);
    return failed;
}
