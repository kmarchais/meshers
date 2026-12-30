// Optional FP64 search for Meshers' unit-periodic cubic splines.
// Compile without contraction. Vertex, face and candidate order match Rust.
#include <cmath>
#include <cuda_runtime.h>
#include <initializer_list>

namespace {
struct Point {
    double x, y, z;
    __device__ double &operator[](int a) { return a == 0 ? x : a == 1 ? y : z; }
};
__device__ Point operator+(Point a, Point b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
__device__ Point operator-(Point a, Point b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
__device__ Point operator*(Point a, double s) { return {a.x * s, a.y * s, a.z * s}; }
__device__ Point operator/(Point a, double s) { return {a.x / s, a.y / s, a.z / s}; }
__device__ double dot(Point a, Point b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
__device__ double squared(Point a) { return dot(a, a); }
__device__ Point cross(Point a, Point b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

struct Basis {
    int knot;
    double4 value, derivative;
};
__device__ Basis basis(double p, double n) {
    double x = p * n;
    if (x < 0 || x >= n) {
        x -= floor(x / n) * n;
        if (x < 0 || x >= n)
            x = 0;
    }
    const int knot = int(x);
    const double t = x - knot, z = 1 - t, q = 1.5 * (t * t);
    const double a = z * z * z / 6, b = (t * t * (t - 2) * 3 + 4) / 6,
                 c = (z * z * (z - 2) * 3 + 4) / 6;
    return {knot, {a, b, c, 1 - a - b - c}, {-0.5 * z * z, -2 * t + q, 0.5 + t - q, 0.5 * (t * t)}};
}
__device__ double contract(const double *v, double4 w) {
    return v[0] * w.x + v[1] * w.y + v[2] * w.z + v[3] * w.w;
}
__device__ double component(double4 v, int i) {
    return i == 0 ? v.x : i == 1 ? v.y : i == 2 ? v.z : v.w;
}

struct Spline {
    const double *coeff;
    int n;
    double scale;

    template <bool gradient> __device__ double sample(Point p, Point &grad) const {
        const Basis x = basis(p.x, n), y = basis(p.y, n), z = basis(p.z, n);
        const int stride = n + 3;
        double value = 0;
        grad = {};
#pragma unroll
        for (int i = 0; i < 4; i++) {
            double plane = 0, dy = 0, dz = 0;
#pragma unroll
            for (int j = 0; j < 4; j++) {
                const double *line = coeff + ((x.knot + i) * stride + y.knot + j) * stride + z.knot;
                const double row = contract(line, z.value);
                plane += component(y.value, j) * row;
                if constexpr (gradient) {
                    dy += component(y.derivative, j) * row;
                    dz += component(y.value, j) * contract(line, z.derivative);
                }
            }
            value += component(x.value, i) * plane;
            if constexpr (gradient) {
                grad.x += component(x.derivative, i) * plane;
                grad.y += component(x.value, i) * dy;
                grad.z += component(x.value, i) * dz;
            }
        }
        if constexpr (gradient)
            grad = (grad * double(n)) / scale;
        return value / scale;
    }
    __device__ double residual(Point p) const {
        Point unused;
        return sample<false>(p, unused);
    }
    __device__ bool project(Point &p) const {
        // Only singletons are sent here. All periodic seams stay on the CPU.
        for (int k = 0; k < 8; k++) {
            Point g;
            const double r = sample<true>(p, g);
            if (fabs(r) < 1e-13)
                return inside(p);
            const double norm2 = squared(g);
            if (norm2 < 1e-16)
                return false;
            p = p - (g * r) / norm2;
            if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z))
                return false;
        }
        return inside(p) && fabs(residual(p)) <= 1e-11;
    }
    __device__ static bool inside(Point p) {
        return p.x >= 0 && p.x <= 1 && p.y >= 0 && p.y <= 1 && p.z >= 0 && p.z <= 1;
    }
};

struct Ring {
    int center, first_cell, end_cell, first_face, end_face;
};
struct Trial {
    Point point;
    double worst, cost;
};
static_assert(sizeof(Trial) == 5 * sizeof(double));
struct Mesh {
    const Point *points;
    const Ring *rings;
    const int4 *cells;
    const int3 *faces;
    const int *ids;
    Spline spline;
    double h, weight;
    int count;

    __device__ Point average(Ring ring) const {
        Point total{};
        for (int i = ring.first_cell; i < ring.end_cell; i++) {
            const int4 c = cells[i];
            for (int id : {c.x, c.y, c.z, c.w})
                if (id != ring.center)
                    total = total + points[id];
        }
        return total * (1.0 / (3 * (ring.end_cell - ring.first_cell)));
    }
};

// Probe pairs, Laplacian moves and the current position are independent.
// A separate launch scores four step lengths along the projected direction.
template <bool line_search> __global__ void project_trials(Mesh mesh, Trial *trials, double step) {
    const int slot = blockIdx.x * blockDim.x + threadIdx.x;
    if (slot >= mesh.count)
        return;
    const Ring ring = mesh.rings[mesh.ids[slot]];
    const Point origin = mesh.points[ring.center];
    Point p = origin;
    const int candidate = blockIdx.y + (line_search ? 9 : 0);
    auto at = [&](int i) -> Trial & { return trials[i * mesh.count + slot]; };
    if constexpr (line_search) {
        Point direction;
        for (int a = 0; a < 3; a++) {
            const Trial lo = at(3 + 2 * a), hi = at(4 + 2 * a);
            const double left = lo.worst < 0 ? at(0).cost : lo.cost;
            const double right = hi.worst < 0 ? at(0).cost : hi.cost;
            direction[a] = isfinite(left) && isfinite(right) ? left - right : 0.0;
        }
        const double length = sqrt(squared(direction));
        if (length <= 1e-15) {
            at(candidate) = {p, -1, INFINITY};
            return;
        }
        p = p + direction * (mesh.h * (step / (1 << blockIdx.y)) * (1.0 / length));
    } else if (candidate == 1 || candidate == 2) {
        p = p + (mesh.average(ring) - p) * (candidate == 1 ? 0.5 : 0.25);
    } else if (candidate >= 3) {
        p[(candidate - 3) / 2] += mesh.h * ((candidate % 2) ? -0.002 : 0.002);
    }
    if (candidate && !mesh.spline.project(p)) {
        at(candidate) = {origin, -1, INFINITY};
    } else {
        at(candidate) = {p, 1, 0};
    }
}

// Eight lanes score one candidate. Evaluate samples concurrently but sum in
// the CPU incidence order: tiny rounding changes can select different moves.
__global__ void score(Mesh mesh, Trial *trials, int offset) {
    const unsigned mask = 0xffu << (8 * (threadIdx.y % 4));
    const int lane = threadIdx.x, slot = blockIdx.x * blockDim.y + threadIdx.y;
    if (slot >= mesh.count)
        return;
    Trial &result = trials[(offset + blockIdx.y) * mesh.count + slot];
    if (result.worst < 0)
        return;
    const Ring ring = mesh.rings[mesh.ids[slot]];
    const Point origin = mesh.points[ring.center], moved = origin + (result.point - origin);
    const auto vertex = [&](int i) { return i == ring.center ? moved : mesh.points[i]; };
    __shared__ double scratch[16][32];
    __shared__ double quality[16][8];
    auto values = scratch[threadIdx.y];
    auto qualities = quality[threadIdx.y];
    double worst = 1, cost = 0;
    for (int first = ring.first_cell; first < ring.end_cell; first += 8) {
        const int active = min(8, ring.end_cell - first);
        if (lane < active) {
            const int4 tet = mesh.cells[first + lane];
            const Point a = vertex(tet.x), b = vertex(tet.y), c = vertex(tet.z), d = vertex(tet.w);
            const double det = dot(b - a, cross(c - a, d - a));
            const double l2 = squared(a - b) + squared(a - c) + squared(a - d) + squared(b - c) +
                              squared(b - d) + squared(c - d);
            const double q =
                det <= mesh.h * mesh.h * mesh.h * 1e-8 ? 0. : 432. * det * det / (l2 * l2 * l2);
            qualities[lane] = q;
            values[lane] = q > 0 ? 1. / (q * q) : INFINITY;
        }
        __syncwarp(mask);
        if (lane == 0)
            for (int i = 0; i < active; i++) {
                worst = fmin(worst, qualities[i]);
                cost += values[i];
            }
        __syncwarp(mask);
    }
    for (int first = ring.first_face; first < ring.end_face; first += 8) {
        const int active = min(8, ring.end_face - first);
        if (lane < active) {
            const int3 face = mesh.faces[first + lane];
            const Point a = vertex(face.x), b = vertex(face.y), c = vertex(face.z);
            Point grad;
            const double r = mesh.spline.sample<true>((a + b + c) / 3., grad);
            const double inv = 1.0 / (sqrt(squared(grad)) * (mesh.h * mesh.h * 0.3));
            auto penalty = [&](double residual) {
                const double err = residual * inv;
                return mesh.weight * err * err;
            };
            values[4 * lane] = penalty(r);
            values[4 * lane + 1] = penalty(mesh.spline.residual((a + b) * 0.5));
            values[4 * lane + 2] = penalty(mesh.spline.residual((b + c) * 0.5));
            values[4 * lane + 3] = penalty(mesh.spline.residual((c + a) * 0.5));
        }
        __syncwarp(mask);
        if (lane == 0)
            for (int i = 0; i < 4 * active; i++)
                cost += values[i];
        __syncwarp(mask);
    }
    if (lane == 0) {
        result.worst = worst;
        result.cost = cost;
    }
}

__global__ void choose(int count, const Trial *trials, Point *out) {
    const int slot = blockIdx.x * blockDim.x + threadIdx.x;
    if (slot >= count)
        return;
    Trial best = trials[slot];
    const double limit = fmin(best.worst, 0.65 * 0.65 * 0.65) - 1e-12;
    for (int i : {1, 2, 9, 10, 11, 12}) {
        const Trial test = trials[i * count + slot];
        if (test.worst >= limit && test.cost < best.cost)
            best = test;
    }
    out[slot] = best.point;
}
} // namespace

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

extern "C" EXPORT int search_wall(cudaStream_t stream, const double *coeff, int n, double scale,
                                  const Ring *rings, const int4 *cells, const int3 *faces,
                                  const Point *points, const int *ids, int count, double h,
                                  double weight, int pass, Trial *scratch, Point *result) {
    Mesh mesh{points, rings, cells, faces, ids, {coeff, n, scale}, h, weight, count};
    const int blocks = (count + 63) / 64;
    project_trials<false><<<dim3(blocks, 9), 64, 0, stream>>>(mesh, scratch, 0.0);
    score<<<dim3((count + 15) / 16, 9), dim3(8, 16), 0, stream>>>(mesh, scratch, 0);
    project_trials<true><<<dim3(blocks, 4), 64, 0, stream>>>(mesh, scratch, pass < 3 ? 0.2 : 0.1);
    score<<<dim3((count + 15) / 16, 4), dim3(8, 16), 0, stream>>>(mesh, scratch, 9);
    choose<<<blocks, 64, 0, stream>>>(count, scratch, result);
    return int(cudaGetLastError());
}
