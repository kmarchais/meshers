// Fields from C++ callables, a sphere pack with one region per sphere, and files.
//
// Build it against an installed prefix with the CMakeLists.txt next to this file.
#include <meshers.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// The layout the library assumes for the structs of the header on 64-bit targets.
// The Rust tests of the library assert the same numbers.
#if UINTPTR_MAX == 0xFFFFFFFFFFFFFFFFu
static_assert(sizeof(meshers_monitor) == 16, "meshers_monitor");
static_assert(sizeof(meshers_callback_field) == 32, "meshers_callback_field");
static_assert(offsetof(meshers_callback_field, has_gradient) == 24, "meshers_callback_field");
static_assert(sizeof(meshers_grid) == 96, "meshers_grid");
static_assert(offsetof(meshers_grid, dims) == 24, "meshers_grid");
static_assert(sizeof(meshers_diagnostics) == 56, "meshers_diagnostics");
static_assert(sizeof(meshers_volume_options) == 160, "meshers_volume_options");
static_assert(offsetof(meshers_volume_options, phase) == 72, "meshers_volume_options");
static_assert(offsetof(meshers_volume_options, adapt) == 112, "meshers_volume_options");
static_assert(offsetof(meshers_volume_options, monitor) == 144, "meshers_volume_options");
static_assert(sizeof(meshers_surface_options) == 136, "meshers_surface_options");
static_assert(offsetof(meshers_surface_options, tolerance) == 64, "meshers_surface_options");
static_assert(offsetof(meshers_surface_options, monitor) == 112, "meshers_surface_options");
static_assert(offsetof(meshers_surface_options, feature_angle) == 128, "meshers_surface_options");
static_assert(sizeof(meshers_surface_metrics) == 128, "meshers_surface_metrics");
static_assert(offsetof(meshers_surface_metrics, euler_characteristic) == 112,
              "meshers_surface_metrics");
#endif

namespace {

void check(meshers_status status, const char *what) {
    if (status != MESHERS_OK) {
        throw std::runtime_error(std::string(what) + ": " + meshers_last_error());
    }
}

struct Free {
    void operator()(meshers_field *field) const noexcept { meshers_field_free(field); }
    void operator()(meshers_particles *particles) const noexcept { meshers_particles_free(particles); }
    void operator()(meshers_mesh *mesh) const noexcept { meshers_mesh_free(mesh); }
};
using Field = std::unique_ptr<meshers_field, Free>;
using Particles = std::unique_ptr<meshers_particles, Free>;
using Mesh = std::unique_ptr<meshers_mesh, Free>;

// A field whose values come from a callable `double(double x, double y, double z)`.
// The callable lives in this object, which must outlive the field: declare it first.
template <class Function> class CallableField {
  public:
    explicit CallableField(Function function) : function_(std::move(function)) {
        meshers_callback_field description;
        meshers_callback_field_init(&description);
        description.evaluate = &CallableField::evaluate;
        description.user = this;
        description.has_gradient = 0; // the library differentiates the values
        description.thread_safe = 1;  // the callable must then be safe to call concurrently
        meshers_field *field = nullptr;
        check(meshers_field_from_callback(&description, &field), "callback field");
        field_.reset(field);
    }
    CallableField(const CallableField &) = delete;
    CallableField &operator=(const CallableField &) = delete;

    const meshers_field *get() const noexcept { return field_.get(); }

  private:
    // No exception may cross into the library: a failure becomes a non-zero return,
    // which cancels the meshing call.
    static int evaluate(void *user, std::size_t count, const double *points, double *values,
                        double * /*gradients*/) noexcept {
        try {
            auto &self = *static_cast<CallableField *>(user);
            for (std::size_t i = 0; i < count; ++i) {
                values[i] = self.function_(points[3 * i], points[3 * i + 1], points[3 * i + 2]);
            }
            return 0;
        } catch (...) {
            return 1;
        }
    }

    Function function_;
    Field field_;
};

Mesh volume(const meshers_field *field, const meshers_volume_options &options) {
    meshers_mesh *mesh = nullptr;
    check(meshers_generate_volume(field, nullptr, &options, &mesh), "volume mesh");
    return Mesh(mesh);
}

void write(const Mesh &mesh, const char *path) {
    check(meshers_mesh_write(mesh.get(), path, MESHERS_FORMAT_AUTO), path);
}

// An ellipsoid given by a lambda that captures its half axes.
void ellipsoid() {
    const std::array<double, 3> half{0.4, 0.3, 0.2};
    CallableField field([half](double x, double y, double z) {
        const double u = (x - 0.5) / half[0], v = (y - 0.5) / half[1], w = (z - 0.5) / half[2];
        return std::sqrt(u * u + v * v + w * w) - 1.0;
    });
    meshers_volume_options options;
    meshers_volume_options_init(&options);
    options.cells[0] = options.cells[1] = options.cells[2] = 16;
    const Mesh mesh = volume(field.get(), options);

    meshers_diagnostics diagnostics;
    diagnostics.struct_size = static_cast<std::uint32_t>(sizeof diagnostics);
    check(meshers_mesh_diagnostics(mesh.get(), &diagnostics), "diagnostics");
    const double pi = 3.14159265358979323846;
    const double exact = 4.0 / 3.0 * pi * half[0] * half[1] * half[2];
    std::printf("ellipsoid: %zu tetrahedra, volume %.5f (exact %.5f)\n",
                meshers_mesh_cell_count(mesh.get()), diagnostics.volume, exact);
    if (std::fabs(diagnostics.volume - exact) > 0.06 * exact) {
        throw std::runtime_error("the ellipsoid volume is off by more than 6 %");
    }
    write(mesh, "ellipsoid.vtu");

    if (meshers_has_surface_meshing() == 0) {
        std::printf("ellipsoid: this build has no surface meshing\n");
        return;
    }
    // A uniform triangle surface of the same solid: equal bounds on the edge length.
    meshers_surface_options surface;
    meshers_surface_options_init(&surface);
    for (int axis = 0; axis < 3; ++axis) {
        surface.bounds_min[axis] = 0.0;
        surface.bounds_max[axis] = 1.0;
    }
    surface.tolerance = 0.01;
    surface.min_length = surface.max_length = 0.05;
    meshers_mesh *raw_surface = nullptr;
    check(meshers_generate_surface(field.get(), nullptr, &surface, &raw_surface), "surface mesh");
    const Mesh triangles(raw_surface);
    meshers_surface_metrics metrics;
    metrics.struct_size = static_cast<std::uint32_t>(sizeof metrics);
    check(meshers_surface_metrics_compute(triangles.get(), &metrics), "metrics");
    std::printf("ellipsoid surface: %zu triangles, edges %.4f to %.4f, closed %d\n",
                metrics.triangles, metrics.edge_min, metrics.edge_max,
                static_cast<int>(metrics.closed));
}

// Three overlapping spheres meshed as one solid, then split into one region each.
void pack() {
    const std::vector<double> centers{0.30, 0.5, 0.5, 0.50, 0.5, 0.5, 0.70, 0.5, 0.5};
    const std::vector<double> radii{0.2, 0.2, 0.2};
    const std::vector<std::uint32_t> ids{1, 2, 3};

    meshers_particles *raw = nullptr;
    check(meshers_particles_create(&raw), "particles");
    const Particles particles(raw);
    check(meshers_particles_add_spheres(particles.get(), centers.data(), radii.data(), ids.data(),
                                        radii.size()),
          "spheres");
    meshers_field *raw_field = nullptr;
    check(meshers_particles_field(particles.get(), &raw_field), "particle field");
    const Field field(raw_field);

    meshers_volume_options options;
    meshers_volume_options_init(&options);
    options.cells[0] = options.cells[1] = options.cells[2] = 24;
    // The spheres meet on sharp circles: the tolerance says how far the mesh may
    // round them.
    options.geometry_tolerance = 0.02;
    Mesh mesh = volume(field.get(), options);
    check(meshers_mesh_label_regions(mesh.get(), field.get()), "regions");

    const std::size_t cells = meshers_mesh_cell_count(mesh.get());
    const std::uint32_t *regions = meshers_mesh_cell_regions(mesh.get());
    const std::set<std::uint32_t> found(regions, regions + cells);
    std::printf("pack: %zu tetrahedra in %zu regions, %zu interface faces\n", cells, found.size(),
                meshers_mesh_interface_count(mesh.get()));
    if (found != std::set<std::uint32_t>(ids.begin(), ids.end())) {
        throw std::runtime_error("the regions are not the three spheres");
    }
    if (meshers_mesh_interface_count(mesh.get()) == 0) {
        throw std::runtime_error("overlapping spheres have no interface");
    }
    write(mesh, "pack.vtu");  // cells with their region
    write(mesh, "pack.inp");  // element sets, node sets and surfaces
    write(mesh, "pack.dat");  // one Tecplot zone per region
}

} // namespace

int main() {
    try {
        if (meshers_abi_version() != MESHERS_ABI_VERSION) {
            throw std::runtime_error("the library and the header have different ABI versions");
        }
        ellipsoid();
        pack();
    } catch (const std::exception &error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
    return 0;
}
