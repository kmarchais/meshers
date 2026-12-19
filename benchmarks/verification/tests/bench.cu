// The driver inserts the checked FP64 and FP32 functions at build time.
#include <cuda_runtime.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <vector>

// PREDICATES

static void check(cudaError_t result) {
    if (result != cudaSuccess) {
        std::fprintf(stderr, "CUDA failure %s\n", cudaGetErrorString(result));
        std::exit(2);
    }
}

struct Query { double3 p[5]; };
static_assert(sizeof(Query) == 120);

template<bool sphere, bool mixed, bool audit>
__global__ void replay(const Query* queries, int* results, int n) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    const auto p = queries[i].p;
    const auto x = p[4], a = sub(p[0], x), b = sub(p[1], x), c = sub(p[2], x);
    int sign = 0;
    if constexpr (mixed) {
        sign = sphere ? fast_sphere(a, b, c, sub(p[3], x)) : fast_orient(a, b, c);
    }
    const int value = sign ? sign : (sphere ? inside(a, b, c, sub(p[3], x))
                                            : orient_filtered(p[0], p[1], p[2], x));
    results[blockIdx.y * n + i] = value;
    if constexpr (audit) results[n + i] = sign;
}

template<bool sphere>
int measure(const char* path, bool timing) {
    std::ifstream input(path, std::ios::binary);
    std::vector<Query> queries;
    std::vector<int8_t> exact;
    Query q;
    int8_t sign;
    while (input.peek() != EOF) {
        if (!input.read(reinterpret_cast<char*>(&q), sizeof(q)) ||
            !input.read(reinterpret_cast<char*>(&sign), sizeof(sign))) return 3;
        queries.push_back(q);
        exact.push_back(sign);
    }
    if (queries.empty() || !input.eof()) return 4;
    const int n = int(queries.size());
    const int copies = 32;
    const dim3 grid((n + 127) / 128, copies);
    const auto bytes = n * sizeof(int);
    Query* device;
    int* results;
    check(cudaMalloc(&device, n * sizeof(Query)));
    check(cudaMalloc(&results, copies * bytes));
    check(cudaMemcpy(device, queries.data(), n * sizeof(Query), cudaMemcpyHostToDevice));
    cudaEvent_t start, end;
    check(cudaEventCreate(&start));
    check(cudaEventCreate(&end));
    auto batch = [&](bool mixed) {
        constexpr int launches = 24;
        check(cudaEventRecord(start));
        for (int i = 0; i < launches; ++i) {
            if (mixed) replay<sphere, true, false><<<grid, 128>>>(device, results, n);
            else replay<sphere, false, false><<<grid, 128>>>(device, results, n);
        }
        check(cudaGetLastError());
        check(cudaEventRecord(end));
        check(cudaEventSynchronize(end));
        float ms;
        check(cudaEventElapsedTime(&ms, start, end));
        return ms * 1000.0 / launches;
    };

    // Profile and check the unchanged baseline before timing any candidate.
    std::vector<int> reference(n), candidate(n * 2);
    batch(false);
    const double profile = batch(false);
    check(cudaMemcpy(reference.data(), results, bytes, cudaMemcpyDeviceToHost));
    replay<sphere, true, true><<<grid.x, 128>>>(device, results, n);
    check(cudaGetLastError());
    check(cudaMemcpy(candidate.data(), results, bytes * 2, cudaMemcpyDeviceToHost));
    int accepted = 0, deferred = 0, differences = 0;
    for (int i = 0; i < n; ++i) {
        const int fast = candidate[n + i];
        accepted += fast != 0;
        differences += reference[i] != candidate[i];
        const int uncertain = sphere ? 0 : 2;
        deferred += candidate[i] == uncertain;
        if ((fast && fast != exact[i]) ||
            (reference[i] != uncertain && reference[i] != exact[i]) ||
            (candidate[i] != uncertain && candidate[i] != exact[i])) {
            std::fprintf(stderr, "Wrong sign at %d, exact %d, baseline %d, fast %d, mixed %d\n",
                         i, int(exact[i]), reference[i], fast, candidate[i]);
            return 5;
        }
    }
    std::printf("queries %d fast %d deferred %d differences %d profile_us %.6f\n",
                n, accepted, deferred, differences, profile);
    if (timing) {
        batch(true);
        batch(false);
        for (int round = 0; round < 16; ++round) {
            const bool flip = round % 2;
            const double first = batch(flip);
            const double second = batch(!flip);
            std::printf("pair_us %.6f %.6f\n", flip ? second : first, flip ? first : second);
        }
        // Check the timed instantiation too, independent of the audit flag.
        replay<sphere, true, false><<<grid, 128>>>(device, results, n);
        check(cudaGetLastError());
        std::vector<int> timed(n * copies);
        check(cudaMemcpy(timed.data(), results, bytes * copies, cudaMemcpyDeviceToHost));
        for (int i = 0; i < n * copies; ++i) {
            if (timed[i] != candidate[i % n]) return 6;
        }
    }
    check(cudaEventDestroy(start));
    check(cudaEventDestroy(end));
    check(cudaFree(device));
    check(cudaFree(results));
    return 0;
}

int main(int argc, char** argv) {
    if (argc != 4) return 1;
    const bool timing = std::atoi(argv[3]) != 0;
    return std::atoi(argv[2]) ? measure<true>(argv[1], timing) : measure<false>(argv[1], timing);
}
