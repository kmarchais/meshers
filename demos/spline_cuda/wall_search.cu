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

    const int *incidence;
    __device__ int4 cell(int i) const { return cells[incidence ? incidence[i] : i]; }
    __device__ Point average(Ring ring) const {
        Point total{};
        for (int i = ring.first_cell; i < ring.end_cell; i++) {
            const int4 c = cell(i);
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

// The opposite midpoint stays fixed for all thirteen trials. Adjacent
// oriented faces also share a moving midpoint. Use the other lane's value
// when both faces fit in one eight-lane batch.
struct Edge {
    double fixed;
    int source;
};
static_assert(sizeof(Edge) == 2 * sizeof(double));
__device__ int next_vertex(int3 f, int center) {
    return f.x == center ? f.y : f.y == center ? f.z : f.x;
}
__device__ int previous_vertex(int3 f, int center) {
    return f.x == center ? f.z : f.y == center ? f.x : f.y;
}

__global__ void cache_edges(Mesh mesh, Edge *cache) {
    const int slot = blockIdx.x * blockDim.y + threadIdx.y;
    if (slot >= mesh.count)
        return;
    const Ring ring = mesh.rings[mesh.ids[slot]];
    const int lane = threadIdx.x;
    for (int first = ring.first_face; first < ring.end_face; first += 8) {
        const int i = first + lane;
        if (i >= ring.end_face)
            break;
        const int3 f = mesh.faces[i];
        const int next = next_vertex(f, ring.center);
        const int prev = previous_vertex(f, ring.center);
        int source = -1;
        for (int j = first; j < min(first + 8, ring.end_face); ++j) {
            if (next_vertex(mesh.faces[j], ring.center) == prev)
                source = j - first;
        }
        cache[i] = {mesh.spline.residual((mesh.points[next] + mesh.points[prev]) * .5), source};
    }
}

// Eight lanes score one candidate. Evaluate samples concurrently but sum in
// the CPU incidence order: tiny rounding changes can select different moves.
__global__ void score(Mesh mesh, Trial *trials, int offset, const Edge *cache) {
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
            const int4 tet = mesh.cell(first + lane);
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
            const bool x = face.x == ring.center, y = face.y == ring.center;
            const Edge edge = cache[first + lane];
            const double next = mesh.spline.residual((moved + (x ? b : y ? c : a)) * .5);
            const unsigned live = ((1u << active) - 1) << (8 * (threadIdx.y % 4));
            const double neighbor = __shfl_sync(live, next, max(edge.source, 0), 8);
            const Point other = x ? c : y ? a : b;
            const double prev =
                edge.source >= 0 ? neighbor : mesh.spline.residual((moved + other) * .5);
            values[4 * lane + 1] = penalty(x ? next : y ? prev : edge.fixed);
            values[4 * lane + 2] = penalty(x ? edge.fixed : y ? next : prev);
            values[4 * lane + 3] = penalty(x ? prev : y ? edge.fixed : next);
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

// Match surface_moves: a bad old face may improve, but a good one
// cannot flip or cross the geometry tolerance.
struct FaceCheck {
    double error;
    bool outward;
};
__device__ FaceCheck inspect(Spline field, Point a, Point b, Point c) {
    Point grad;
    const Point center = (a + b + c) / 3.;
    auto distance = [&](Point p) {
        const double r = field.sample<true>(p, grad);
        return r == 0 ? 0. : fabs(r) / sqrt(squared(grad));
    };
    double error = distance(center);
    const bool outward = dot(cross(b - a, c - a), grad) > 0;
    for (Point mid : {(a + b) * .5, (b + c) * .5, (c + a) * .5})
        error = fmax(error, distance(mid));
    return {error, outward};
}

__device__ bool accept_wall(Mesh mesh, Ring ring, Point candidate, double tolerance, bool guard) {
    const Point origin = mesh.points[ring.center], moved = origin + (candidate - origin);
    if (!Spline::inside(candidate) || !(fabs(mesh.spline.residual(candidate)) <= 1e-11))
        return false;
    auto vertex = [&](int id) { return id == ring.center ? moved : mesh.points[id]; };
    for (int i = ring.first_face; i < ring.end_face; i++) {
        const int3 f = mesh.faces[i];
        const FaceCheck after = inspect(mesh.spline, vertex(f.x), vertex(f.y), vertex(f.z));
        if (!isfinite(after.error))
            return false;
        if (after.error > tolerance || (guard && !after.outward)) {
            const FaceCheck before =
                inspect(mesh.spline, mesh.points[f.x], mesh.points[f.y], mesh.points[f.z]);
            if (after.error > fmax(tolerance, before.error) ||
                (guard && before.outward && !after.outward))
                return false;
        }
    }
    return true;
}

__global__ void choose(Mesh mesh, const Trial *trials, Point *out, double tolerance, bool guard) {
    const int count = mesh.count;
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
    if (tolerance >= 0. && best.cost < trials[slot].cost &&
        !accept_wall(mesh, mesh.rings[mesh.ids[slot]], best.point, tolerance, guard))
        best = trials[slot];
    out[slot] = best.point;
}

// A free vertex has no surface cost. Its tetrahedral quality gradient
// replaces the six projected finite differences used for wall vertices.
__device__ Point det_gradient(int4 ids, int center, Point e1, Point e2, Point e3) {
    if (ids.y == center)
        return cross(e2, e3);
    if (ids.z == center)
        return cross(e3, e1);
    if (ids.w == center)
        return cross(e1, e2);
    return (cross(e2, e3) + cross(e3, e1) + cross(e1, e2)) * -1.;
}

template <bool gradient>
__device__ Trial interior_cost(Mesh mesh, Ring ring, Point p, Point &grad, double floor,
                               double cap) {
    const Point origin = mesh.points[ring.center], moved = origin + (p - origin);
    const auto vertex = [&](int id) { return id == ring.center ? moved : mesh.points[id]; };
    Trial trial{p, 1., 0.};
    for (int i = ring.first_cell; i < ring.end_cell; ++i) {
        const int4 ids = mesh.cell(i);
        const Point a = vertex(ids.x), b = vertex(ids.y), c = vertex(ids.z), d = vertex(ids.w);
        const double det = dot(b - a, cross(c - a, d - a));
        if (det <= mesh.h * mesh.h * mesh.h * 1e-8) {
            if constexpr (gradient)
                grad = {};
            return {p, 0., INFINITY};
        }
        const double l2 = squared(a - b) + squared(a - c) + squared(a - d) + squared(b - c) +
                          squared(b - d) + squared(c - d);
        const double q = 432. * det * det / (l2 * l2 * l2);
        trial.worst = fmin(trial.worst, q);
        if (trial.worst < floor)
            return {p, trial.worst, INFINITY};
        const double cost = 1. / (q * q);
        trial.cost += cost;
        if constexpr (gradient) {
            const Point gd = det_gradient(ids, ring.center, b - a, c - a, d - a);
            const Point gl = (origin * 4. - (a + b + c + d)) * 2.;
            grad = grad + (gl * (6. * cost / l2) - gd * (4. * cost / det));
        } else if (trial.cost >= cap)
            break;
    }
    return trial;
}

// Keep the separate worst-element search for poor, stalled cavities.
__device__ Point improve_worst(Mesh mesh, Ring ring, bool project, double old) {
    const Point origin = mesh.points[ring.center];
    auto quality = [&](Point &p) {
        if (!(project ? mesh.spline.project(p) : Spline::inside(p)))
            return old;
        Point unused;
        return interior_cost<false>(mesh, ring, p, unused, 0., INFINITY).worst;
    };
    Point dir;
    for (int i = 0; i < 3; i++) {
        Point hi = origin, lo = origin;
        hi[i] += mesh.h * .002;
        lo[i] -= mesh.h * .002;
        dir[i] = quality(hi) - quality(lo);
    }
    Point best = origin;
    double best_q = old;
    const double length = sqrt(squared(dir));
    if (length > 1e-15) {
        for (double step : {.2, .1, .05, .025, .0125}) {
            Point p = origin + dir * (mesh.h * step * (1. / length));
            const double q = quality(p);
            if (q > best_q + 1e-12) {
                best = p;
                best_q = q;
            }
        }
    }
    return best;
}

__global__ void interior_moves(Mesh mesh, int count, double step, Point *out) {
    const int slot = blockIdx.x * blockDim.x + threadIdx.x;
    if (slot >= count)
        return;
    const Ring ring = mesh.rings[mesh.ids[slot]];
    const Point origin = mesh.points[ring.center];
    Point grad{};
    Trial best = interior_cost<true>(mesh, ring, origin, grad, 0., INFINITY);
    if (best.worst > .8 * .8 * .8) {
        out[slot] = origin;
        return;
    }
    const double old = best.worst, limit = fmin(old, .65 * .65 * .65) - 1e-12;
    // A vertex within the projection band can have no listed wall faces.
    Point normal;
    const bool project = fabs(mesh.spline.sample<true>(origin, normal)) < 1e-8;
    if (project && squared(normal) > 1e-16)
        grad = grad - normal * (dot(grad, normal) / squared(normal));
    const auto attempt = [&](Point p) {
        if (!(project ? mesh.spline.project(p) : Spline::inside(p)))
            return;
        Point unused;
        const Trial trial = interior_cost<false>(mesh, ring, p, unused, limit, best.cost);
        if (trial.worst >= limit && trial.cost < best.cost)
            best = trial;
    };
    const Point delta = mesh.average(ring) - origin;
    attempt(origin + delta * .5);
    attempt(origin + delta * .25);
    const double length = sqrt(squared(grad));
    if (length > 1e-15) {
        for (int j = 0; j < 4; j++)
            attempt(origin - grad * (mesh.h * (step / (1 << j)) * (1. / length)));
    }
    out[slot] = old < .65 * .65 * .65 && best.point.x == origin.x && best.point.y == origin.y &&
                        best.point.z == origin.z
                    ? improve_worst(mesh, ring, project, old)
                    : best.point;
}

} // namespace

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

extern "C" EXPORT int optimize_vertices(cudaStream_t stream, const double *coeff, int n,
                                        double scale, const Ring *rings, const int4 *cells,
                                        const int3 *faces, const Point *points, const int *ids,
                                        int count, double h, double weight, int pass,
                                        Trial *scratch, Point *result, const int *incidence,
                                        int interior, double tolerance, int guard, Edge *cache) {
    Mesh mesh{points, rings, cells, faces, ids, {coeff, n, scale}, h, weight, count, incidence};
    if (interior > 0) {
        Mesh free = mesh;
        free.ids += count;
        interior_moves<<<(interior + 63) / 64, 64, 0, stream>>>(
            free, interior, pass < 3 ? 0.2 : 0.1, result + count);
    }
    if (count == 0)
        return int(cudaGetLastError());
    const int blocks = (count + 63) / 64;
    cache_edges<<<(count + 15) / 16, dim3(8, 16), 0, stream>>>(mesh, cache);
    project_trials<false><<<dim3(blocks, 9), 64, 0, stream>>>(mesh, scratch, 0.0);
    score<<<dim3((count + 15) / 16, 9), dim3(8, 16), 0, stream>>>(mesh, scratch, 0, cache);
    project_trials<true><<<dim3(blocks, 4), 64, 0, stream>>>(mesh, scratch, pass < 3 ? 0.2 : 0.1);
    score<<<dim3((count + 15) / 16, 4), dim3(8, 16), 0, stream>>>(mesh, scratch, 9, cache);
    choose<<<blocks, 64, 0, stream>>>(mesh, scratch, result, tolerance, guard);
    return int(cudaGetLastError());
}

// Bulk operations for the same unit-periodic, negative spline field.
// Rust still assigns cut IDs, checks both sides of each face and performs splits.
namespace {
struct Crossing {
    Point a, b;
    double fa, fb;
};

__global__ void solve_crossings(Spline field, const Crossing *edges, int count, Point *out) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;
    const Crossing edge = edges[i];
    double lo = 0, hi = 1, flo = edge.fa, fhi = edge.fb;
    double t = flo / (flo - fhi);
    for (int step = 0; step < 40; ++step) {
        const double f = field.residual(edge.a + (edge.b - edge.a) * t);
        if (fabs(f) < 1e-13)
            break;
        if ((f < 0) == (flo < 0)) {
            lo = t;
            flo = f;
        } else {
            hi = t;
            fhi = f;
        }
        const double secant = (lo * fhi - hi * flo) / (fhi - flo);
        t = secant > lo + 0.05 * (hi - lo) && secant < hi - 0.05 * (hi - lo) ? secant
                                                                             : (lo + hi) * 0.5;
    }
    out[i] = edge.a + (edge.b - edge.a) * t;
}

using Key = unsigned long long;

// Exact unordered triples fit in 63 bits on this path. Probe collisions by
// comparing full keys. A separate owner word distinguishes one, two or more
// incidents, even if several threads insert the same face concurrently.
__global__ void pair_faces(const int4 *cells, int count, Key *keys, int *owners, int *mates) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;
    const int4 t = cells[i / 4];
    const int a = i % 4 == 0 ? t.w : t.x, b = i % 4 == 1 ? t.w : t.y, c = i % 4 == 2 ? t.w : t.z;
    const int low = min(a, min(b, c)), high = max(a, max(b, c)), mid = a + b + c - low - high;
    const Key key = 1 + ((Key(low) << 42) | (Key(mid) << 21) | Key(high));
    Key hash = key * 0x9e3779b97f4a7c15ull;
    hash ^= hash >> 32;
    int slot = int(unsigned(hash) * Key(count) >> 32);
    for (int probe = 0; probe < count; ++probe) {
        const Key prior = atomicCAS(keys + slot, 0ull, key);
        if (prior == 0 || prior == key) {
            const int other = atomicCAS(owners + slot, 0, i + 1);
            if (other == 0)
                return;
            if (other < 0 || atomicCAS(owners + slot, other, -1) != other) {
                mates[i] = -2;
                return;
            }
            mates[i] = other - 1;
            mates[other - 1] = i;
            return;
        }
        if (++slot == count)
            slot = 0;
    }
    mates[i] = -2;
}

__device__ bool plane(double x) { return x == 0. || x == 1.; }
__device__ bool settled(Spline field, Point p, double limit) {
    Point grad;
    double value = field.sample<true>(p, grad);
    double slope = sqrt(squared(grad));
    return isfinite(slope) && slope > 0 && fabs(value) / slope <= limit;
}

// Only certify a smooth, resolved surface. A marginal sample or a possible
// fold delegates the entire refinement round to the ordinary CPU algorithm.
__device__ bool smooth_edge(Spline field, Point a, Point b, Point na, Point nb, double tol,
                            double cosine) {
    for (int axis = 0; axis < 3; ++axis) {
        if (a[axis] == b[axis] && plane(a[axis]))
            na[axis] = nb[axis] = 0.;
    }
    const double la = sqrt(squared(na)), lb = sqrt(squared(nb));
    if (la > 1e-12 && lb > 1e-12) {
        na = na / la;
        nb = nb / lb;
        const double c = dot(na, nb);
        if (c <= cosine) {
            const Point m = (a + b) * 0.5;
            const double ra = dot(na, m - a), rb = dot(nb, m - b), det = 1. - c * c;
            if (det >= 1e-9) {
                const Point x = m + na * ((c * rb - ra) / det) + nb * ((c * ra - rb) / det);
                if (sqrt(squared(x - m)) > tol)
                    return false;
            }
        }
    }
    return settled(field, (a + b) * 0.5, 0.25 * tol);
}

__global__ void check_refinement(Spline field, const Point *points, const int3 *faces, int count,
                                 double tol, double cosine, int *retry) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count)
        return;
    const int3 f = faces[i];
    Point a = points[f.x], b = points[f.y], c = points[f.z];
    for (int k = 0; k < 3; ++k)
        if (plane(a[k]) && a[k] == b[k] && a[k] == c[k])
            return;
    Point na, nb, nc;
    field.sample<true>(a, na);
    field.sample<true>(b, nb);
    field.sample<true>(c, nc);
    if (!settled(field, (a + b + c) / 3., 0.25 * tol) ||
        !smooth_edge(field, a, b, na, nb, tol, cosine) ||
        !smooth_edge(field, b, c, nb, nc, tol, cosine) ||
        !smooth_edge(field, c, a, nc, na, tol, cosine))
        atomicExch(retry, 1);
}

// Match the existing coverage grid's storage precision. Sampling itself is FP64.
__global__ void sample_grid(Spline field, int nx, int ny, int nz, float *grid) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= nx * ny * nz)
        return;
    const int x = i % nx, y = (i / nx) % ny, z = i / (nx * ny);
    grid[i] = float(
        field.residual({(x + 0.5) * (1. / nx), (y + 0.5) * (1. / ny), (z + 0.5) * (1. / nz)}));
}
} // namespace

extern "C" EXPORT int cut_edges(cudaStream_t stream, const double *coeff, int n, double scale,
                                const Crossing *rows, int count, Point *output) {
    solve_crossings<<<(count + 127) / 128, 128, 0, stream>>>({coeff, n, scale}, rows, count,
                                                             output);
    return int(cudaGetLastError());
}
extern "C" EXPORT int match_faces(cudaStream_t stream, const int4 *cells, int count, Key *keys,
                                  int *owners, int *mates) {
    pair_faces<<<(count + 127) / 128, 128, 0, stream>>>(cells, count, keys, owners, mates);
    return int(cudaGetLastError());
}
extern "C" EXPORT int screen_wall(cudaStream_t stream, const double *coeff, int n, double scale,
                                  const Point *points, const int3 *faces, int count,
                                  double tolerance, double cosine, int *retry) {
    check_refinement<<<(count + 127) / 128, 128, 0, stream>>>({coeff, n, scale}, points, faces,
                                                              count, tolerance, cosine, retry);
    return int(cudaGetLastError());
}
extern "C" EXPORT int coverage_grid(cudaStream_t stream, const double *coeff, int n, double scale,
                                    int nx, int ny, int nz, float *grid) {
    sample_grid<<<(nx * ny * nz + 127) / 128, 128, 0, stream>>>({coeff, n, scale}, nx, ny, nz,
                                                                grid);
    return int(cudaGetLastError());
}

// The BCC lattice has axis edges on both sublattices, eight corner-to-center
// edges per cell and one diagonal per cap square. Check both cap diagonals,
// even when only one is used. Sample every same-side edge without slope
// pruning. Any ambiguous sample sends the entire search back to the host.
namespace {
__device__ bool gap_free(Spline field, Point a, Point b, int samples, double depth) {
    double left = field.residual(a), right = field.residual(b);
    if (!isfinite(left) || !isfinite(right))
        return false;
    if (left == 0 || right == 0 || (left > 0) != (right > 0))
        return true;
    for (int k = 1; k <= samples; ++k) {
        const Point p = a + (b - a) * (double(k) / (samples + 1));
        const double v = field.residual(p);
        if (!isfinite(v))
            return false;
        if (v != 0 && (v > 0) != (left > 0) && !settled(field, p, depth))
            return false;
    }
    return true;
}

__global__ void check_lattice(Spline field, const Point *points, int3 cells, int samples,
                              double depth, int *retry) {
    const int i = blockIdx.x * blockDim.x + threadIdx.x;
    const int nx = cells.x, ny = cells.y, nz = cells.z;
    const int sx = nx + 1, sy = ny + 1, corners = sx * sy * (nz + 1);
    const int direction = blockIdx.y;
    if (i >= corners)
        return;
    const int step[] = {1, sx, sx * sy}, extent[] = {nx, ny, nz};
    if (direction < 11) {
        if (i >= nx * ny * nz)
            return;
        const int coord[] = {i % nx, (i / nx) % ny, i / (nx * ny)};
        const int center = corners + i;
        if (direction < 8) {
            const int corner =
                coord[0] + (direction & 1) +
                sx * (coord[1] + ((direction >> 1) & 1) + sy * (coord[2] + (direction >> 2)));
            if (!gap_free(field, points[corner], points[center], samples, depth))
                atomicExch(retry, 1);
        } else {
            const int axis = direction - 8;
            const int stride[] = {1, nx, nx * ny};
            if (coord[axis] + 1 < extent[axis] &&
                !gap_free(field, points[center], points[center + stride[axis]], samples, depth))
                atomicExch(retry, 1);
        }
        return;
    }
    const int coord[] = {i % sx, (i / sx) % sy, i / (sx * sy)};
    const int axis = direction - 11;
    if (coord[axis] < extent[axis] &&
        !gap_free(field, points[i], points[i + step[axis]], samples, depth))
        atomicExch(retry, 1);
    const int u = (axis + 1) % 3, v = (axis + 2) % 3;
    if ((coord[axis] == 0 || coord[axis] == extent[axis]) && coord[u] < extent[u] &&
        coord[v] < extent[v]) {
        const int du = min(step[u], step[v]), dv = max(step[u], step[v]);
        if (!gap_free(field, points[i], points[i + du + dv], samples, depth) ||
            !gap_free(field, points[i + du], points[i + dv], samples, depth))
            atomicExch(retry, 1);
    }
}
} // namespace

extern "C" EXPORT int screen_lattice(cudaStream_t stream, const double *coeff, int n, double scale,
                                     const Point *points, int nx, int ny, int nz, int samples,
                                     double depth, int *retry) {
    unsigned corners = unsigned(nx + 1) * (ny + 1) * (nz + 1);
    check_lattice<<<dim3((corners + 127) / 128, 14), 128, 0, stream>>>(
        {coeff, n, scale}, points, make_int3(nx, ny, nz), samples, depth, retry);
    return int(cudaGetLastError());
}
