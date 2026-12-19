// Fixed-boundary Delaunay region selection. Input order is old cells followed
// by candidates. The final stable compaction preserves this order.
#include <cuda_runtime.h>
#include <cub/device/device_radix_sort.cuh>
#include <cub/device/device_select.cuh>
#include <cuda/atomic>
#include <cuda/std/tuple>
#include <algorithm>
#include <cfloat>
#include <cstdint>

namespace {
using U = std::uint32_t;
using Bits = unsigned long long;
constexpr U absent = ~0u;
constexpr U block = 256;
constexpr U blocks(U n) { return (n + block - 1) / block; }

struct Tet { std::size_t v[4]; };
struct alignas(16) Face { U a, b, c, incident; };
struct ByVertices {
    __host__ __device__ auto operator()(Face& f) const {
        return cuda::std::tie(f.a, f.b, f.c);
    }
};
struct Counts { U output, removed, invalid, uncertain; };
struct Stats {
    std::uint64_t bytes;
    Counts counts;
    float ms[7];
};
static_assert(sizeof(double3) == 24 && sizeof(Face) == 16 && sizeof(Counts) == 16);

__device__ Face face(U a, U b, U c, U cell) {
    const U reversed = (a > b) ^ (b > c) ^ (a > c);
    const U lo = min(a, min(b, c)), hi = max(a, max(b, c));
    return {lo, a ^ b ^ c ^ lo ^ hi, hi, 2 * cell + reversed};
}

__global__ void emit(const Tet* cells, U n, U vertices, Face* keys, U* parent, Counts* stats) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i > n) return;
    parent[i] = i;
    if (i == n) return; // the outside component
    const auto [a,b,c,d] = cells[i].v;
    if (a >= vertices || b >= vertices || c >= vertices || d >= vertices ||
        a == b || a == c || a == d || b == c || b == d || c == d) {
        atomicExch(&stats->invalid, 1u);
    }
    keys[4*i]   = face(a,c,b,i);
    keys[4*i+1] = face(a,b,d,i);
    keys[4*i+2] = face(a,d,c,i);
    keys[4*i+3] = face(b,c,d,i);
}

__device__ bool same(Face a, Face b) {
    return a.a == b.a && a.b == b.b && a.c == b.c;
}

using Link = cuda::atomic_ref<U, cuda::thread_scope_device>;

// All updates point to a smaller index, including path splitting. No cell
// payload depends on observing a link until the next kernel boundary.
__device__ U root(U* parent, U i) {
    for (;;) {
        Link link(parent[i]);
        U p = link.load(cuda::memory_order_relaxed);
        if (p == i) return i;
        const U next = Link(parent[p]).load(cuda::memory_order_relaxed);
        if (p == next) return p;
        link.compare_exchange_strong(p, next, cuda::memory_order_relaxed);
        i = next;
    }
}

__device__ void join(U* parent, U a, U b) {
    for (;;) {
        a = root(parent, a);
        b = root(parent, b);
        if (a == b) return;
        const U hi = max(a,b);
        U expected = hi;
        if (Link(parent[hi]).compare_exchange_strong(expected, min(a,b), cuda::memory_order_relaxed))
            return;
    }
}

__global__ void connect(const Face* faces, U n, U old, U* parent, Counts* stats) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= 4*n) return;
    const Face key = faces[i];
    if (i && same(key, faces[i-1])) return;
    // At most one incident cell per (mesh, orientation).
    U slots[4] = {absent, absent, absent, absent};
    for (U j = i; j < 4*n && same(key, faces[j]); ++j) {
        const U value = faces[j].incident;
        const U cell = value >> 1;
        const U slot = 2 * (cell >= old) + (value & 1);
        if (slots[slot] != absent) {
            atomicExch(&stats->invalid, 1u);
            return;
        }
        slots[slot] = cell;
    }
    // Cancel common oriented faces first. Cross remaining internal faces
    // within each mesh. An unmatched face pins its component to the outside.
    for (U side = 0; side < 2; ++side) {
        if (slots[side] != absent && slots[side+2] != absent) {
            join(parent, slots[side], slots[side+2]);
            slots[side] = slots[side+2] = absent;
        }
    }
    for (U mesh = 0; mesh < 4; mesh += 2) {
        const U a = slots[mesh], b = slots[mesh+1];
        if (a != absent || b != absent) join(parent, a == absent ? n : a, b == absent ? n : b);
    }
}

__device__ double3 diff(double3 a, double3 b) {
    return {a.x-b.x, a.y-b.y, a.z-b.z};
}
__device__ double dot3(double3 u, double3 v) {
    return u.x*v.x + u.y*v.y + u.z*v.z;
}

// Match meshers_core::quality on physical coordinates, with FMA disabled.
__device__ double score(const double3* p, Tet t) {
    const double3 a = p[t.v[0]], b = p[t.v[1]], c = p[t.v[2]], d = p[t.v[3]];
    const auto u = diff(c,a), v = diff(d,a);
    const double det = dot3(diff(b,a), {u.y*v.z-u.z*v.y, u.z*v.x-u.x*v.z, u.x*v.y-u.y*v.x});
    if (!(det > 0.)) return 0.;
    const double3 edges[] = {diff(a,b), diff(a,c), diff(a,d), diff(b,c), diff(b,d), diff(c,d)};
    double sum = 0.;
    for (auto e : edges) sum += dot3(e,e);
    return 12. * pow(det / 2., 2. / 3.) / sum;
}

__global__ void reduce_quality(const double3* p, const Tet* cells, U n, U old,
                               U* parent, Bits* worst) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i > n) return;
    const U r = root(parent, i);
    Link(parent[i]).store(r, cuda::memory_order_relaxed);
    if (i == n || r == root(parent, n)) return;
    // Unsigned bit order agrees with numeric order on nonnegative doubles.
    const double q = score(p, cells[i]);
    if (isfinite(q)) atomicMin(worst + 2*r + (i >= old), Bits(__double_as_longlong(q)));
}

__global__ void decide(const U* parent, const Bits* worst, U n, U old, double tolerance,
                       unsigned char* keep, Counts* stats) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const U r = parent[i];
    bool take = false;
    if (r != parent[n] && worst[2*r] != ~Bits(0) && worst[2*r+1] != ~Bits(0)) {
        const double threshold = __longlong_as_double(worst[2*r]) + tolerance;
        const double after = __longlong_as_double(worst[2*r+1]);
        // Host and device pow can round differently. Route close decisions
        // to the original selector, without changing its acceptance rule.
        if (fabs(after - threshold) <= 32. * DBL_EPSILON) atomicExch(&stats->uncertain, 1u);
        take = after > threshold;
    }
    keep[i] = (i >= old) == take;
    if (i < old && take) atomicAdd(&stats->removed, 1u);
}

struct Buffers {
    double3* points{};
    Tet *cells{}, *output{};
    Face *a{}, *b{};
    U* parent{};
    Bits* worst{};
    unsigned char* keep{};
    Counts* counts{};
    void* temp{};
    cudaEvent_t events[8]{};
    ~Buffers() {
        for (auto event : events) if (event) cudaEventDestroy(event);
        cudaFree(points); cudaFree(cells); cudaFree(output);
        cudaFree(a); cudaFree(b); cudaFree(parent); cudaFree(worst);
        cudaFree(keep); cudaFree(counts); cudaFree(temp);
    }
};
} // namespace

#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
#define CHECK(expr) do { auto status = (expr); if (status != cudaSuccess) return status; } while (0)

// Called after the CPU has repaired deferred insertions and restored vertex IDs.
API int select_regions(const double3* points, U vertices, const Tet* original, U old,
                       const Tet* hull, U added, double tolerance, Tet* out, Stats* stats) {
    // Limit both the CUB item count and 4*i indexing to signed 32-bit range.
    if (!old || std::uint64_t(old) + added > 0x7fffffffu / 4) return cudaErrorInvalidValue;
    const U n = old + added;
    Buffers d;
    *stats = {};
    auto alloc = [&](auto** ptr, std::size_t bytes) {
        stats->bytes += bytes;
        return cudaMalloc(ptr, bytes);
    };
    CHECK(alloc(&d.points, vertices * sizeof(double3)));
    CHECK(alloc(&d.cells, n * sizeof(Tet)));
    CHECK(alloc(&d.output, n * sizeof(Tet)));
    CHECK(alloc(&d.a, 4*n * sizeof(Face)));
    CHECK(alloc(&d.b, 4*n * sizeof(Face)));
    CHECK(alloc(&d.parent, (n+1) * sizeof(U)));
    CHECK(alloc(&d.worst, 2*n * sizeof(Bits)));
    CHECK(alloc(&d.keep, n));
    CHECK(alloc(&d.counts, sizeof(Counts)));
    cub::DoubleBuffer<Face> faces(d.a, d.b);
    std::size_t sort_bytes = 0, select_bytes = 0;
    CHECK(cub::DeviceRadixSort::SortKeys(nullptr, sort_bytes, faces, 4*n, ByVertices{}));
    CHECK(cub::DeviceSelect::Flagged(nullptr, select_bytes, d.cells, d.keep, d.output, &d.counts->output, n));
    CHECK(alloc(&d.temp, std::max(sort_bytes, select_bytes)));
    for (auto& event : d.events) CHECK(cudaEventCreate(&event));

    CHECK(cudaEventRecord(d.events[0]));
    CHECK(cudaMemcpy(d.points, points, vertices * sizeof(double3), cudaMemcpyHostToDevice));
    CHECK(cudaMemcpy(d.cells, original, old * sizeof(Tet), cudaMemcpyHostToDevice));
    if (added) CHECK(cudaMemcpy(d.cells+old, hull, added * sizeof(Tet), cudaMemcpyHostToDevice));
    CHECK(cudaEventRecord(d.events[1]));
    CHECK(cudaMemset(d.counts, 0, sizeof(Counts)));
    emit<<<blocks(n+1),block>>>(d.cells, n, vertices, faces.Current(), d.parent, d.counts);
    CHECK(cudaGetLastError());
    CHECK(cudaEventRecord(d.events[2]));
    CHECK(cub::DeviceRadixSort::SortKeys(d.temp, sort_bytes, faces, 4*n, ByVertices{}));
    CHECK(cudaEventRecord(d.events[3]));
    connect<<<blocks(4*n),block>>>(faces.Current(), n, old, d.parent, d.counts);
    CHECK(cudaGetLastError());
    CHECK(cudaMemcpy(&stats->counts, d.counts, sizeof(Counts), cudaMemcpyDeviceToHost));
    if (stats->counts.invalid) return cudaErrorInvalidValue;
    CHECK(cudaEventRecord(d.events[4]));
    CHECK(cudaMemset(d.worst, 0xff, 2*n * sizeof(Bits)));
    reduce_quality<<<blocks(n+1),block>>>(d.points, d.cells, n, old, d.parent, d.worst);
    CHECK(cudaGetLastError());
    decide<<<blocks(n),block>>>(d.parent, d.worst, n, old, tolerance, d.keep, d.counts);
    CHECK(cudaGetLastError());
    CHECK(cudaEventRecord(d.events[5]));
    CHECK(cub::DeviceSelect::Flagged(d.temp, select_bytes, d.cells, d.keep, d.output, &d.counts->output, n));
    CHECK(cudaEventRecord(d.events[6]));
    CHECK(cudaMemcpy(&stats->counts, d.counts, sizeof(Counts), cudaMemcpyDeviceToHost));
    if (stats->counts.output > n) return cudaErrorInvalidValue;
    CHECK(cudaMemcpy(out, d.output, stats->counts.output * sizeof(Tet), cudaMemcpyDeviceToHost));
    CHECK(cudaEventRecord(d.events[7]));
    CHECK(cudaEventSynchronize(d.events[7]));
    for (int j = 0; j < 7; ++j) {
        CHECK(cudaEventElapsedTime(&stats->ms[j], d.events[j], d.events[j+1]));
    }
    return cudaSuccess;
}
