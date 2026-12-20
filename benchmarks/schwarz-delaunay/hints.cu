// Search hints only. The CPU makes every topology decision with robust predicates.
// For site i, search a power-of-two prefix that predates its insertion batch.
#include <cuda_runtime.h>
#include <cstdint>
#include <cfloat>

namespace {
constexpr int block_size = 128;

__global__ void nearest(const double3* sites, std::uint32_t* hints, int lag) {
    const int i = blockIdx.x;
    const int limit = i > lag ? 1 << (31 - __clz(i - lag)) : 0;
    const auto p = sites[i];
    double best = DBL_MAX;
    unsigned vertex = 0;
    for (int j = threadIdx.x; j < limit; j += block_size) {
        const auto q = sites[j];
        const double x = p.x - q.x, y = p.y - q.y, z = p.z - q.z;
        const double d = x*x + y*y + z*z;
        if (d < best) {
            best = d;
            vertex = j;
        }
    }
    __shared__ double distance[block_size];
    __shared__ unsigned index[block_size];
    const unsigned t = threadIdx.x;
    distance[t] = best;
    index[t] = vertex;
    for (unsigned stride = block_size / 2; stride; stride /= 2) {
        __syncthreads();
        if (t < stride) {
            const unsigned other = t + stride;
            if (distance[other] < distance[t] ||
                (distance[other] == distance[t] && index[other] < index[t])) {
                distance[t] = distance[other];
                index[t] = index[other];
            }
        }
    }
    if (t == 0) hints[i] = index[0];
}

template<class T> struct Buffer {
    T* ptr = nullptr;
    ~Buffer() { if (ptr) cudaFree(ptr); }
};
}

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif

// All allocations and transfers are inside the measured call. Synchronous D2H
// also reports asynchronous execution failures before the hints reach Rust.
extern "C" EXPORT int search_hints(const double* xyz, int n, int lag, std::uint32_t* out) {
    if (!xyz || !out || n < 1 || n > 250000 || lag < 1) return cudaErrorInvalidValue;
    Buffer<double3> points;
    Buffer<std::uint32_t> result;
    auto err = cudaMalloc(&points.ptr, n * sizeof(double3));
    if (err != cudaSuccess) return err;
    err = cudaMalloc(&result.ptr, n * sizeof(*out));
    if (err != cudaSuccess) return err;
    err = cudaMemcpy(points.ptr, xyz, n * sizeof(double3), cudaMemcpyHostToDevice);
    if (err != cudaSuccess) return err;
    nearest<<<n, block_size>>>(points.ptr, result.ptr, lag);
    err = cudaGetLastError();
    if (err != cudaSuccess) return err;
    return cudaMemcpy(out, result.ptr, n * sizeof(*out), cudaMemcpyDeviceToHost);
}
