// A resident, read-only snapshot for each batch. Rust publishes changes between
// batches, including both ends of every modified adjacency link.
#include <cuda_runtime.h>
#include <cuda/std/algorithm>
#include <nvtx3/nvToolsExt.h>
#include <cooperative_groups.h>
#include <cooperative_groups/scan.h>
#include <cstdint>
#include <new>
#include <algorithm>

using U = std::uint32_t;
constexpr U outside = ~0u;
constexpr U mask = (1u << 28) - 1;
constexpr U block = 128;
struct Cell { U v[4], next[4]; };
struct Update { U id; Cell cell; };
struct Query { U site, start; };
struct Plan { U count, record[64]; };
static_assert(sizeof(double3) == 24 && sizeof(Update) == 36 && sizeof(Plan) == 260);

__device__ double3 sub(double3 a, double3 b) {
    return {a.x-b.x,a.y-b.y,a.z-b.z};
}
__device__ double lift(double3 a) { return a.x*a.x + a.y*a.y + a.z*a.z; }
__device__ double maxabs(double3 a) { return fmax(fabs(a.x),fmax(fabs(a.y),fabs(a.z))); }
__device__ double det(double3 a, double3 b, double3 c) {
    return a.x*(b.y*c.z-b.z*c.y)+a.y*(b.z*c.x-b.x*c.z)+a.z*(b.x*c.y-b.y*c.x);
}

// The study uses integer coordinates on the 2^-40 predicate grid. Differences
// are exact. Each expanded determinant has 72 terms bounded by scale^5.
// Reject a wide band around zero and let Rust's adaptive predicates decide.
__device__ int inside(double3 a,double3 b,double3 c,double3 d) {
    const double s=fmax(fmax(maxabs(a),maxabs(b)),fmax(maxabs(c),maxabs(d)));
    const double limit=1e-12*s*s*s*s*s;
    // Meshers uses the opposite orientation to the in-sphere determinant.
    const double v=lift(a)*det(b,c,d)-lift(b)*det(a,c,d)
                  +lift(c)*det(a,b,d)-lift(d)*det(a,b,c);
    return v > limit ? 1 : (v < -limit ? -1 : 0);
}

__global__ void apply(Cell* mesh, const Update* delta, U count) {
    const U i=blockDim.x*blockIdx.x+threadIdx.x;
    if (i<count) mesh[delta[i].id]=delta[i].cell;
}

__device__ U discover(const double3* p,const Cell* mesh,Query query,Plan& plan) {
    const auto x=p[query.site];
    U id=query.start;
    // The walk is only a heuristic. A filtered positive conflict is required
    // before growing the cavity, even if a walk face lies near zero.
    for (U step=0;;++step) {
        if (step==192) return 1;
        const Cell t=mesh[id];
        if (t.v[3]==outside) return 2;
        const auto a=sub(p[t.v[0]],x),b=sub(p[t.v[1]],x);
        const auto c=sub(p[t.v[2]],x),d=sub(p[t.v[3]],x);
        const int hit=inside(a,b,c,d);
        if (!hit) return 3;
        if (hit>0) break;
        if (det(a,c,b)<0) id=t.next[0];
        else if (det(a,b,d)<0) id=t.next[1];
        else if (det(a,d,c)<0) id=t.next[2];
        else if (det(b,c,d)<0) id=t.next[3];
        else return 1;
    }
    U n=1;
    plan.record[0]=id;
    for (U k=0;k<n;++k) {
        const Cell t=mesh[plan.record[k]];
        U faces=0;
        for (U j=0;j<4;++j) {
            const U other=t.next[j];
            bool known=false;
            for (U l=0;l<n;++l) {
                if ((plan.record[l]&mask)==other) { known=true; break; }
            }
            if (known) continue;
            const Cell next=mesh[other];
            if (next.v[3]==outside) return 2;
            const int hit=inside(sub(p[next.v[0]],x),sub(p[next.v[1]],x),
                                 sub(p[next.v[2]],x),sub(p[next.v[3]],x));
            if (!hit) return 3;
            if (hit<0) faces|=1u<<(28+j);
            else {
                if (n==64) return 4;
                plan.record[n++]=other;
            }
        }
        plan.record[k]|=faces;
    }
    plan.count=n;
    return 0;
}

// A later batch always uses larger stamps. Within the batch the earliest
// insertion wins. This avoids clearing a mesh-sized owner array on each pass.
__global__ void claim(const double3* p,const Cell* mesh,const Query* q,Plan* out,
                      U* owner,U count,U stamp) {
    const U i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    Plan& plan=out[i];
    const U error=discover(p,mesh,q[i],plan);
    if (error) {
        plan.count=0;
        plan.record[0]=error;
        return;
    }
    for (U j=0;j<plan.count;++j) atomicMax(owner+(plan.record[j]&mask),stamp-i);
}

__global__ void resolve(const Cell* mesh,Plan* out,const U* owner,U count,U stamp) {
    const U i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=count) return;
    Plan& plan=out[i];
    for (U j=0;j<plan.count;++j) {
        const U rec=plan.record[j], id=rec&mask;
        bool lost=owner[id]>stamp-i;
        for (U f=0;f<4;++f)
            if ((rec&(1u<<(28+f))) && owner[mesh[id].next[f]]>stamp-i) lost=true;
        if (lost) {
            plan.count=0;
            plan.record[0]=5;
            return;
        }
    }
}

struct Device {
    double3* sites{};
    Cell* cells{};
    U* owners{};
    Query* queries{};
    Plan* plans{};
    Update* delta{};
    U capacity{}, width{}, stamp{};
    cudaEvent_t begin{}, end{};
    ~Device() {
        cudaFree(sites);cudaFree(cells);cudaFree(owners);
        cudaFree(queries);cudaFree(plans);cudaFree(delta);
        cudaEventDestroy(begin);cudaEventDestroy(end);
    }
};
#ifdef _WIN32
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif
#define CHECK(expr) do { auto status=(expr); if (status!=cudaSuccess) return status; } while(0)

API void begin_range(const char* label) { nvtxRangePushA(label); }
API void end_range() { nvtxRangePop(); }

API void release_device(Device* d) { delete d; }
API int create_device(Device** dst,const double3* sites,U n,U capacity,U width) {
    Device* d=*dst=new(std::nothrow) Device;
    if (!d) return cudaErrorMemoryAllocation;
    d->width=width;
    d->capacity=capacity;
    CHECK(cudaMalloc(&d->sites,n*sizeof(double3)));
    CHECK(cudaMemcpy(d->sites,sites,n*sizeof(double3),cudaMemcpyHostToDevice));
    CHECK(cudaMalloc(&d->cells,capacity*sizeof(Cell)));
    CHECK(cudaMalloc(&d->owners,capacity*sizeof(U)));
    CHECK(cudaMemset(d->owners,0,capacity*sizeof(U)));
    CHECK(cudaMalloc(&d->queries,width*sizeof(Query)));
    CHECK(cudaMalloc(&d->plans,width*sizeof(Plan)));
    CHECK(cudaMemset(d->plans,0,width*sizeof(Plan)));
    CHECK(cudaMalloc(&d->delta,65536*sizeof(Update)));
    CHECK(cudaEventCreate(&d->begin));
    CHECK(cudaEventCreate(&d->end));
    return cudaSuccess;
}
API int search_device(Device* d,const Update* updates,U n,const Query* q,U count,
                      Plan* plans,float* ms) {
    if (!count || count>d->width || n==0 || updates[n-1].id>=d->capacity)
        return cudaErrorInvalidValue;
    for (U offset=0;offset<n;offset+=65536) {
        const U m=std::min(n-offset,65536u);
        CHECK(cudaMemcpy(d->delta,updates+offset,m*sizeof(Update),cudaMemcpyHostToDevice));
        apply<<<(m+block-1)/block,block>>>(d->cells,d->delta,m);
        CHECK(cudaGetLastError());
    }
    CHECK(cudaMemcpy(d->queries,q,count*sizeof(Query),cudaMemcpyHostToDevice));
    d->stamp+=count;
    const auto blocks=(count+block-1)/block;
    CHECK(cudaEventRecord(d->begin));
    claim<<<blocks,block>>>(d->sites,d->cells,d->queries,d->plans,d->owners,count,d->stamp);
    CHECK(cudaGetLastError());
    resolve<<<blocks,block>>>(d->cells,d->plans,d->owners,count,d->stamp);
    CHECK(cudaGetLastError());
    CHECK(cudaEventRecord(d->end));
    CHECK(cudaMemcpy(plans,d->plans,count*sizeof(Plan),cudaMemcpyDeviceToHost));
    CHECK(cudaEventElapsedTime(ms,d->begin,d->end));
    return cudaSuccess;
}

// ---------------------------------------------------------------------------
// Full GPU-resident Bowyer-Watson commit engine:
// Discovery, conflict resolution, replacement construction, internal face
// stitching (via edge-fan walk on the read-only snapshot), slot allocation,
// and adjacency commits all run on the GPU across waves. Only sites hitting
// uncertain predicates, cavity overflow, or stalled walks defer to CPU.
// ---------------------------------------------------------------------------

constexpr U MAX_CAVITY = 96;
constexpr U MAX_NEW = 2 * MAX_CAVITY + 2; // 194

struct ResidentPlan { U count, record[MAX_CAVITY]; };

struct Staged {
    U slot;
    U outside_cell;
    U outside_side;
    Cell cell;
};

struct WaveCounters {
    U num_cells;
    U staged_count;
    U dead_count;
    U next_retry_count;
    U deferred_count;
    U committed;
    U conflicts;
    U total_dead;
    U rejected[5]; // 0:walk, 1:orient/stitch, 2:uncertain, 3:overflow, 4:capacity
};

struct ResidentStats {
    U num_cells;
    U deferred_count;
    U waves;
    U committed;
    U conflicts;
    U total_dead;
    U rejected[5];
    float kernel_ms;
    float transfer_ms;
    std::uint64_t allocated_bytes;
    U small_waves, peak_wave, sm_count;
};

#ifdef MESHERS_FP32_ORIENTATION
#include "orientation.cuh"
#endif

__device__ int orient_filtered(double3 pa, double3 pb, double3 pc, double3 x) {
    const auto a = sub(pa, x), b = sub(pb, x), c = sub(pc, x);
#ifdef MESHERS_FP32_ORIENTATION
    // Only a certified nonzero sign can bypass the original FP64 filter.
    const int sign = fast_orient(a, b, c);
    if (sign != 0) return sign;
#endif
    if ((a.x == 0.0 && b.x == 0.0 && c.x == 0.0) ||
        (a.y == 0.0 && b.y == 0.0 && c.y == 0.0) ||
        (a.z == 0.0 && b.z == 0.0 && c.z == 0.0)) {
        return 0;
    }
    const double s = fmax(maxabs(a), fmax(maxabs(b), maxabs(c)));
    const double limit = 1e-11 * s * s * s;
    const double v = det(a, b, c);
    return v > limit ? 1 : (v < -limit ? -1 : 2);
}

__device__ bool noncollinear_filtered(double3 pa, double3 pb, double3 pc) {
    const auto u = sub(pb, pa), w = sub(pc, pa);
    const double cx = u.y * w.z - u.z * w.y;
    const double cy = u.z * w.x - u.x * w.z;
    const double cz = u.x * w.y - u.y * w.x;
    const double s = fmax(maxabs(u), maxabs(w));
    const double s2 = s * s;
    return (cx * cx + cy * cy + cz * cz) > 1e-22 * s2 * s2;
}

__device__ int conflict_cell(const double3* p, const Cell* mesh, U id, double3 x) {
    const Cell t = mesh[id];
    if (t.v[3] != outside) {
        return inside(sub(p[t.v[0]], x), sub(p[t.v[1]], x),
                      sub(p[t.v[2]], x), sub(p[t.v[3]], x));
    }
    const int s = orient_filtered(p[t.v[0]], p[t.v[1]], p[t.v[2]], x);
    if (s == 2) return 0;
    if (s < 0) return 1;
    if (s > 0) return -1;
    // Exact axis-aligned coplanar hull face: conflicts iff finite neighbour conflicts.
    const Cell fin = mesh[t.next[0]];
    if (fin.v[3] == outside) return 0;
    return inside(sub(p[fin.v[0]], x), sub(p[fin.v[1]], x),
                  sub(p[fin.v[2]], x), sub(p[fin.v[3]], x));
}

__device__ U reserve_slots(U* counter, U n, U limit) {
    if (n == 0) return 0;
    U cur = atomicAdd(counter, 0u);
    while (cur + n <= limit) {
        U prev = atomicCAS(counter, cur, cur + n);
        if (prev == cur) return cur;
        cur = prev;
    }
    return outside;
}

// Combine variable-size requests from the surviving lanes. If the combined
// reservation does not fit, retry individually to preserve progress near capacity.
__device__ U atomic_alloc(U* counter, U n, U limit) {
    if (!n) return 0;
    namespace cg = cooperative_groups;
    const auto group = cg::coalesced_threads();
    const U end = cg::inclusive_scan(group, n);
    const U total = group.shfl(end, group.size() - 1);
    U base = 0;
    if (group.thread_rank() == 0) base = reserve_slots(counter, total, limit);
    base = group.shfl(base, 0);
    return base == outside ? reserve_slots(counter, n, limit) : base + (end - n);
}

__global__ void init_incident_kernel(const Cell* cells, U num_cells, U* incident, U* fallback_hint) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= num_cells) return;
    const Cell c = cells[i];
    if (c.v[0] != outside && c.v[3] != outside) {
        // Several cells can share a vertex. Any finite cell is a valid hint.
        for (U v : c.v) atomicExch(incident + v, i);
        atomicExch(fallback_hint, i);
    }
}

struct WaveLaunch {
    U count, stamp, num_cells;
    U* retry_out;
};

// Specialize the same kernels for host launch arguments or a graph's
// device-resident arguments. The claim and staging rules stay identical.
__device__ WaveLaunch wave_args(WaveLaunch args) { return args; }
__device__ WaveLaunch wave_args(const WaveLaunch* args) { return *args; }

__device__ void fill_site(const U* retry_in, U retry_count, U take_retry,
                          const U* remaining, U pos, U take_fresh,
                          U* wave, U* retry_out) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < take_retry) {
        wave[i] = retry_in[i];
    } else if (i < take_retry + take_fresh) {
        wave[i] = remaining[pos + (i - take_retry)];
    }
    // Preserve any unpopped retries at the front of retry_out.
    const U leftover = retry_count - take_retry;
    if (i < leftover) {
        retry_out[i] = retry_in[take_retry + i];
    }
}

__global__ void fill_wave_kernel(const U* retry_in, U retry_count, U take_retry,
                                 const U* remaining, U pos, U take_fresh,
                                 U* wave, U* retry_out) {
    fill_site(retry_in, retry_count, take_retry, remaining, pos, take_fresh, wave, retry_out);
}

__device__ U discover_resident(const double3* p, const Cell* mesh, const U* incident,
                               const U* hints, U num_sites, U num_cells, U fallback_hint,
                               U site, ResidentPlan& plan) {
    const auto x = p[site];
    const U hv = hints[site];
    U id = (hv < num_sites) ? incident[hv] : outside;
    if (id >= num_cells || mesh[id].v[0] == outside || mesh[id].v[3] == outside) {
        id = fallback_hint;
        if (id >= num_cells || mesh[id].v[0] == outside || mesh[id].v[3] == outside) {
            id = site % num_cells;
            for (U probe = 0; probe < num_cells; ++probe) {
                if (mesh[id].v[0] != outside && mesh[id].v[3] != outside) break;
                id = (id + 1 == num_cells) ? 0 : id + 1;
            }
        }
    }
    for (U step = 0; ; ++step) {
        if (step == 512) return 1;
        const Cell t = mesh[id];
        if (t.v[3] == outside) {
            const int hit = conflict_cell(p, mesh, id, x);
            if (hit == 0) return 3;
            if (hit > 0) break;
            return 1;
        }
        const auto a = sub(p[t.v[0]], x), b = sub(p[t.v[1]], x);
        const auto c = sub(p[t.v[2]], x), d = sub(p[t.v[3]], x);
        const int hit = inside(a, b, c, d);
        if (!hit) return 3;
        if (hit > 0) break;
        if (det(a, c, b) < 0) id = t.next[0];
        else if (det(a, b, d) < 0) id = t.next[1];
        else if (det(a, d, c) < 0) id = t.next[2];
        else if (det(b, c, d) < 0) id = t.next[3];
        else return 1;
    }
    U n = 1;
    plan.record[0] = id;
    for (U k = 0; k < n; ++k) {
        const Cell t = mesh[plan.record[k]];
        U faces_mask = 0;
        for (U j = 0; j < 4; ++j) {
            const U other = t.next[j];
            bool known = false;
            for (U l = 0; l < n; ++l) {
                if ((plan.record[l] & mask) == other) { known = true; break; }
            }
            if (known) continue;
            const int hit = conflict_cell(p, mesh, other, x);
            if (hit == 0) return 3;
            if (hit < 0) faces_mask |= 1u << (28 + j);
            else {
                if (n == MAX_CAVITY) return 4;
                plan.record[n++] = other;
            }
        }
        plan.record[k] |= faces_mask;
    }
    plan.count = n;
    return 0;
}

template<class Args>
__global__ void claim_resident(const double3* p, const Cell* mesh, const U* incident,
                               const U* hints, const U* wave, ResidentPlan* out, U* owner,
                               U num_sites, const U* fallback_hint, Args args) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    const WaveLaunch launch = wave_args(args);
    if (i >= launch.count) return;
    // Scan private scratch while growing the cavity. Publish only the live
    // records so the inner membership loop doesn't traverse global plans.
    ResidentPlan plan;
    const U error = discover_resident(p, mesh, incident, hints, num_sites, launch.num_cells,
                                      *fallback_hint, wave[i], plan);
    if (error) {
        out[i].count = 0;
        out[i].record[0] = error;
        return;
    }
    out[i].count = plan.count;
    const U my_stamp = launch.stamp - i;
    for (U j = 0; j < plan.count; ++j) {
        out[i].record[j] = plan.record[j];
        atomicMax(owner + (plan.record[j] & mask), my_stamp);
    }
}

template<class Args>
__global__ void resolve_and_stage(const double3* p, const Cell* mesh, const U* wave,
                                  const ResidentPlan* plans, const U* owner,
                                  Args args, U cell_cap, U staged_cap, U dead_cap,
                                  WaveCounters* state, Staged* staged, U* dead_slots,
                                  U* deferred_cpu) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    const WaveLaunch launch = wave_args(args);
    if (i >= launch.count) return;
    U* retry_out = launch.retry_out;
    const U site = wave[i];
    const ResidentPlan& plan = plans[i];
    if (plan.count == 0) {
        const U err = plan.record[0];
        const U idx = atomicAdd(&state->deferred_count, 1);
        deferred_cpu[idx] = site;
        if (err >= 1 && err <= 5) atomicAdd(&state->rejected[err - 1], 1);
        return;
    }

    const U my_stamp = launch.stamp - i;
    const U n_rem = plan.count;
    for (U j = 0; j < n_rem; ++j) {
        const U rec = plan.record[j], id = rec & mask;
        if (owner[id] > my_stamp) {
            const U r = atomicAdd(&state->next_retry_count, 1);
            retry_out[r] = site;
            atomicAdd(&state->conflicts, 1);
            return;
        }
        const Cell t = mesh[id];
        for (U f = 0; f < 4; ++f) {
            if ((rec & (1u << (28 + f))) && owner[t.next[f]] > my_stamp) {
                const U r = atomicAdd(&state->next_retry_count, 1);
                retry_out[r] = site;
                atomicAdd(&state->conflicts, 1);
                return;
            }
        }
    }

    // Pass 1: enumerate exposed faces, check orientations/collinearity, find outside back-links.
    const double3 x = p[site];
    U n_new = 0;
    U finite_new = 0;
    uint8_t offset[MAX_CAVITY];
    uint8_t exp_cell_idx[MAX_NEW];
    uint8_t exp_face[MAX_NEW];
    uint8_t exp_out_side[MAX_NEW];
    U exp_outside[MAX_NEW];
    U new_v[MAX_NEW][4];

    for (U k = 0; k < n_rem; ++k) {
        offset[k] = static_cast<uint8_t>(n_new);
        const U rec = plan.record[k];
        const U fmask = rec >> 28;
        if (!fmask) continue;
        const U id = rec & mask;
        const Cell t_in = mesh[id];
        const U faces[4][3] = {
            {t_in.v[0], t_in.v[2], t_in.v[1]},
            {t_in.v[0], t_in.v[1], t_in.v[3]},
            {t_in.v[0], t_in.v[3], t_in.v[2]},
            {t_in.v[1], t_in.v[2], t_in.v[3]}
        };
        for (U f = 0; f < 4; ++f) {
            if (!(fmask & (1u << f))) continue;
            if (n_new >= MAX_NEW) {
                deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
                atomicAdd(&state->rejected[3], 1);
                return;
            }
            const U out_id = t_in.next[f];
            const Cell t_out = mesh[out_id];
            U out_side = 4;
            for (U s = 0; s < 4; ++s) {
                if (t_out.next[s] == id) { out_side = s; break; }
            }
            if (out_side == 4) {
                deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
                atomicAdd(&state->rejected[1], 1);
                return;
            }
            U nv[4];
            if (t_in.v[3] != outside) {
                const U a = faces[f][0], b = faces[f][1], c = faces[f][2];
                if (orient_filtered(p[a], p[c], p[b], x) != -1) {
                    deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
                    atomicAdd(&state->rejected[1], 1);
                    return;
                }
                nv[0] = a; nv[1] = c; nv[2] = b; nv[3] = site;
                ++finite_new;
            } else if (f == 0) {
                // Infinite cell [a,b,c,INF], face 0 faces finite neighbour t_out.
                const U a = t_in.v[0], b = t_in.v[1], c = t_in.v[2];
                if (orient_filtered(p[a], p[b], p[c], x) != -1) {
                    deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
                    atomicAdd(&state->rejected[1], 1);
                    return;
                }
                nv[0] = a; nv[1] = b; nv[2] = c; nv[3] = site;
                ++finite_new;
            } else {
                // Infinite cell [a,b,c,INF], face 1/2/3 produces a new infinite cell.
                U u0, u1;
                if (f == 1) { u0 = t_in.v[0]; u1 = t_in.v[1]; }
                else if (f == 2) { u0 = t_in.v[2]; u1 = t_in.v[0]; }
                else { u0 = t_in.v[1]; u1 = t_in.v[2]; }
                if (!noncollinear_filtered(p[u0], p[u1], x)) {
                    deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
                    atomicAdd(&state->rejected[1], 1);
                    return;
                }
                nv[0] = u0; nv[1] = u1; nv[2] = site; nv[3] = outside;
            }
            exp_cell_idx[n_new] = static_cast<uint8_t>(k);
            exp_face[n_new] = static_cast<uint8_t>(f);
            exp_out_side[n_new] = static_cast<uint8_t>(out_side);
            exp_outside[n_new] = out_id;
            for (U q = 0; q < 4; ++q) new_v[n_new][q] = nv[q];
            ++n_new;
        }
    }
    if (finite_new == 0) {
        deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
        atomicAdd(&state->rejected[1], 1);
        return;
    }

    // Pass 2: stitch internal replacement faces via edge-fan walk on the read-only snapshot.
    uint8_t twin_m[MAX_NEW][4];
    for (U m = 0; m < n_new; ++m) {
        const bool ext = (new_v[m][3] == outside);
        const U base = ext ? 1u : 0u;
        const U origin_id = plan.record[exp_cell_idx[m]] & mask;
        const U origin_f = exp_face[m];
        for (U j = 0; j < 4; ++j) {
            if (j == base) {
                twin_m[m][j] = 255;
                continue;
            }
            U ep, eq;
            if (!ext) {
                if (j == 1) { ep = new_v[m][0]; eq = new_v[m][1]; }
                else if (j == 2) { ep = new_v[m][0]; eq = new_v[m][2]; }
                else { ep = new_v[m][1]; eq = new_v[m][2]; }
            } else {
                if (j == 0) { ep = new_v[m][0]; eq = new_v[m][1]; }
                else if (j == 2) { ep = new_v[m][0]; eq = outside; }
                else { ep = new_v[m][1]; eq = outside; }
            }
            U cur_id = origin_id;
            U cur_f = origin_f;
            bool found = false;
            U found_id = 0, found_f = 0;
            for (U step = 0; step < 64; ++step) {
                const Cell ct = mesh[cur_id];
                U next_f = 4;
                for (U k = 0; k < 4; ++k) {
                    if (k != 3 - cur_f && ct.v[k] != ep && ct.v[k] != eq) {
                        next_f = 3 - k;
                        break;
                    }
                }
                if (next_f == 4) break;
                const U nbr = ct.next[next_f];
                if (owner[nbr] != my_stamp) {
                    found = true;
                    found_id = cur_id;
                    found_f = next_f;
                    break;
                }
                const Cell nt = mesh[nbr];
                U back_f = 4;
                for (U f2 = 0; f2 < 4; ++f2) {
                    if (nt.next[f2] == cur_id) { back_f = f2; break; }
                }
                if (back_f == 4) break;
                cur_id = nbr;
                cur_f = back_f;
            }
            if (!found) {
                deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
                atomicAdd(&state->rejected[1], 1);
                return;
            }
            U m2 = n_new;
            for (U k2 = 0; k2 < n_rem; ++k2) {
                const U r2 = plan.record[k2];
                if ((r2 & mask) == found_id) {
                    const U fm2 = r2 >> 28;
                    if (fm2 & (1u << found_f)) {
                        m2 = offset[k2] + __popc(fm2 & ((1u << found_f) - 1));
                    }
                    break;
                }
            }
            if (m2 >= n_new || m2 == m) {
                deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
                atomicAdd(&state->rejected[1], 1);
                return;
            }
            twin_m[m][j] = static_cast<uint8_t>(m2);
        }
    }

    // Pass 3: allocate staging / dead / cell slots and emit finalized replacement cells.
    const U stage_base = atomic_alloc(&state->staged_count, n_new, staged_cap);
    if (stage_base == outside) {
        retry_out[atomicAdd(&state->next_retry_count, 1)] = site;
        return;
    }
    const U n_dead = (n_rem > n_new) ? (n_rem - n_new) : 0;
    const U dead_base = atomic_alloc(&state->dead_count, n_dead, dead_cap);
    if (n_dead > 0 && dead_base == outside) {
        for (U m = 0; m < n_new; ++m) staged[stage_base + m].slot = outside;
        retry_out[atomicAdd(&state->next_retry_count, 1)] = site;
        return;
    }
    const U extra = (n_new > n_rem) ? (n_new - n_rem) : 0;
    const U cell_base = atomic_alloc(&state->num_cells, extra, cell_cap);
    if (extra > 0 && cell_base == outside) {
        for (U m = 0; m < n_new; ++m) staged[stage_base + m].slot = outside;
        for (U d = 0; d < n_dead; ++d) dead_slots[dead_base + d] = outside;
        deferred_cpu[atomicAdd(&state->deferred_count, 1)] = site;
        atomicAdd(&state->rejected[4], 1);
        return;
    }

    U slots[MAX_NEW];
    const U reuse = (n_new < n_rem) ? n_new : n_rem;
    for (U m = 0; m < reuse; ++m) slots[m] = plan.record[m] & mask;
    for (U m = reuse; m < n_new; ++m) slots[m] = cell_base + (m - reuse);
    for (U d = 0; d < n_dead; ++d) dead_slots[dead_base + d] = plan.record[n_new + d] & mask;
    if (n_dead > 0) atomicAdd(&state->total_dead, n_dead);

    for (U m = 0; m < n_new; ++m) {
        const U base = (new_v[m][3] == outside) ? 1u : 0u;
        Staged s;
        s.slot = slots[m];
        s.outside_cell = exp_outside[m];
        s.outside_side = exp_out_side[m];
        for (U q = 0; q < 4; ++q) s.cell.v[q] = new_v[m][q];
        for (U j = 0; j < 4; ++j) {
            s.cell.next[j] = (j == base) ? exp_outside[m] : slots[twin_m[m][j]];
        }
        staged[stage_base + m] = s;
    }
    atomicAdd(&state->committed, 1);
}

__device__ void commit_cell(Cell* cells, U* incident, U* fallback_hint,
                            const Staged* staged, U k) {
    const Staged s = staged[k];
    if (s.slot == outside) return;
    cells[s.slot] = s.cell;
    cells[s.outside_cell].next[s.outside_side] = s.slot;
    if (s.cell.v[3] != outside) {
        for (U v : s.cell.v) atomicExch(incident + v, s.slot);
        if ((k & 255u) == 0u) atomicExch(fallback_hint, s.slot);
    }
}

__global__ void commit_staged_kernel(Cell* cells, U* incident, U* fallback_hint,
                                     const Staged* staged, U count) {
    const U k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k < count) commit_cell(cells, incident, fallback_hint, staged, k);
}

__device__ void mark_dead(Cell* cells, const U* dead_slots, U k) {
    const U slot = dead_slots[k];
    if (slot == outside) return;
    cells[slot].v[0] = outside;
    cells[slot].v[3] = outside;
}

__global__ void mark_dead_kernel(Cell* cells, const U* dead_slots, U count) {
    const U k = blockIdx.x * blockDim.x + threadIdx.x;
    if (k < count) mark_dead(cells, dead_slots, k);
}

struct WaveLoop;
struct ResidentDevice {
    double3* sites{};
    Cell* cells{};
    U* owners{};
    U* incident{};
    U* hints{};
    U* remaining{};
    U* wave{};
    U* retry_a{};
    U* retry_b{};
    U* deferred{};
    ResidentPlan* plans{};
    Staged* staged{};
    U* dead_slots{};
    WaveCounters* state{};
    WaveLoop* loop{};
    U* fallback_hint{};
    U num_sites{}, capacity{}, max_wave{}, staged_cap{}, dead_cap{};
    std::uint64_t allocated_bytes{};
    cudaEvent_t ev_begin{}, ev_end{};
    ~ResidentDevice() {
        cudaFree(sites); cudaFree(cells); cudaFree(owners); cudaFree(incident);
        cudaFree(hints); cudaFree(remaining); cudaFree(wave); cudaFree(retry_a);
        cudaFree(retry_b); cudaFree(deferred); cudaFree(plans); cudaFree(staged);
        cudaFree(dead_slots); cudaFree(state); cudaFree(fallback_hint);
        if (loop) cudaFree(loop);
        cudaEventDestroy(ev_begin); cudaEventDestroy(ev_end);
    }
};

API void release_resident(ResidentDevice* d) { delete d; }

API int create_resident(ResidentDevice** dst, const double3* sites, U num_sites,
                        const U* hints, U capacity, U max_wave) {
    if (!num_sites || !capacity || !max_wave || max_wave > outside / 40u)
        return cudaErrorInvalidValue;
    ResidentDevice* d = *dst = new (std::nothrow) ResidentDevice;
    if (!d) return cudaErrorMemoryAllocation;
    d->num_sites = num_sites;
    d->capacity = capacity;
    d->max_wave = max_wave;
    // A wave of one must still fit a complete patch or it can retry forever.
    d->staged_cap = std::max(MAX_NEW, max_wave * 40u);
    d->dead_cap = std::max(MAX_CAVITY, max_wave * 8u);
    auto alloc = [&](auto** ptr, std::size_t bytes) -> cudaError_t {
        d->allocated_bytes += bytes;
        return cudaMalloc(ptr, bytes);
    };
    CHECK(alloc(&d->sites, std::size_t(num_sites) * sizeof(double3)));
    CHECK(cudaMemcpy(d->sites, sites, std::size_t(num_sites) * sizeof(double3), cudaMemcpyHostToDevice));
    CHECK(alloc(&d->hints, std::size_t(num_sites) * sizeof(U)));
    CHECK(cudaMemcpy(d->hints, hints, std::size_t(num_sites) * sizeof(U), cudaMemcpyHostToDevice));
    CHECK(alloc(&d->cells, std::size_t(capacity) * sizeof(Cell)));
    CHECK(alloc(&d->owners, std::size_t(capacity) * sizeof(U)));
    CHECK(cudaMemset(d->owners, 0, std::size_t(capacity) * sizeof(U)));
    CHECK(alloc(&d->incident, std::size_t(num_sites) * sizeof(U)));
    CHECK(cudaMemset(d->incident, 0xFF, std::size_t(num_sites) * sizeof(U)));
    CHECK(alloc(&d->remaining, std::size_t(num_sites) * sizeof(U)));
    CHECK(alloc(&d->wave, std::size_t(max_wave) * sizeof(U)));
    CHECK(alloc(&d->retry_a, std::size_t(num_sites) * sizeof(U)));
    CHECK(alloc(&d->retry_b, std::size_t(num_sites) * sizeof(U)));
    CHECK(alloc(&d->deferred, std::size_t(num_sites) * sizeof(U)));
    CHECK(alloc(&d->plans, std::size_t(max_wave) * sizeof(ResidentPlan)));
    CHECK(alloc(&d->staged, std::size_t(d->staged_cap) * sizeof(Staged)));
    CHECK(alloc(&d->dead_slots, std::size_t(d->dead_cap) * sizeof(U)));
    CHECK(alloc(&d->state, sizeof(WaveCounters)));
    CHECK(alloc(&d->fallback_hint, sizeof(U)));
    CHECK(cudaEventCreate(&d->ev_begin));
    CHECK(cudaEventCreate(&d->ev_end));
    return cudaSuccess;
}

// The old size rule is a floor. While a wave still has few warps per SM,
// trade some additional conflicts for more simultaneous insertions.
__host__ __device__ constexpr U wave_target(U cells, U limit, U sm_count, U feedback) {
    using cuda::std::min;
    using cuda::std::max;
    const U original = max(256u, cells / 192u);
    return min(limit, max(original, min(feedback, 64u * sm_count)));
}

__host__ __device__ constexpr U adjust_wave(U width, U retries, U percent) {
    if (!percent) return 0;
    const auto rate = std::uint64_t(retries) * 100;
    if (rate > std::uint64_t(width) * (percent + 3)) return width - width / 8;
    if (rate + 3ull * width < std::uint64_t(width) * percent) return width + width / 8;
    return width;
}

static_assert(adjust_wave(400, 200, 60) == 450 && adjust_wave(400, 240, 60) == 400);
static_assert(adjust_wave(400, 260, 60) == 350 && adjust_wave(400, 0, 0) == 0);
static_assert(wave_target(192 * 8000, 4096, 100, 9000) == 4096);
static_assert(wave_target(192 * 8000, 16384, 100, 9000) == 8000);
static_assert(wave_target(192 * 1000, 16384, 100, 9000) == 6400);

#include "wave_graph.cuh"

#ifdef MESHERS_CAPTURE_CONFLICTS
#include "../conflicts/capture.cuh"
#endif

API int run_resident_waves(ResidentDevice* d,
                     const Cell* init_cells, U init_count,
                     const U* rest_sites, U rest_count,
                     Cell* out_cells, U out_cells_cap,
                     U* out_deferred, U out_deferred_cap,
                     U retry_percent, ResidentStats* stats_out) {
    if (!d || init_count == 0 || init_count > d->capacity ||
        out_cells_cap < d->capacity || out_deferred_cap < rest_count || retry_percent >= 100) {
        return cudaErrorInvalidValue;
    }
    int device = 0, sm_count = 0;
    CHECK(cudaGetDevice(&device));
    CHECK(cudaDeviceGetAttribute(&sm_count, cudaDevAttrMultiProcessorCount, device));
    stats_out->sm_count = sm_count;
    stats_out->small_waves = stats_out->peak_wave = 0;
    float transfer_ms = 0.0f;
    float kernel_ms = 0.0f;
    float dt = 0.0f;

    CHECK(cudaEventRecord(d->ev_begin));
    CHECK(cudaMemcpy(d->cells, init_cells, std::size_t(init_count) * sizeof(Cell), cudaMemcpyHostToDevice));
    if (rest_count > 0) {
        CHECK(cudaMemcpy(d->remaining, rest_sites, std::size_t(rest_count) * sizeof(U), cudaMemcpyHostToDevice));
    }
    CHECK(cudaEventRecord(d->ev_end));
    CHECK(cudaEventSynchronize(d->ev_end));
    CHECK(cudaEventElapsedTime(&dt, d->ev_begin, d->ev_end));
    transfer_ms += dt;

    WaveCounters h_state{};
    h_state.num_cells = init_count;
    CHECK(cudaMemcpy(d->state, &h_state, sizeof(WaveCounters), cudaMemcpyHostToDevice));

    CHECK(cudaEventRecord(d->ev_begin));
    init_incident_kernel<<<(init_count + block - 1) / block, block>>>(d->cells, init_count, d->incident, d->fallback_hint);
    CHECK(cudaGetLastError());
    CHECK(cudaEventRecord(d->ev_end));
    CHECK(cudaEventSynchronize(d->ev_end));
    CHECK(cudaEventElapsedTime(&dt, d->ev_begin, d->ev_end));
    kernel_ms += dt;

    U pos = 0;
    U retry_count = 0;
    U stamp = 0;
    U waves = 0;
    U feedback = 0;
    U* retry_in = d->retry_a;
    U* retry_out = d->retry_b;
#ifdef MESHERS_CAPTURE_CONFLICTS
    ConflictCapture capture;
#endif

    if (d->loop && rest_count) {
        CHECK(run_wave_graph(d, rest_count, retry_percent, *stats_out, h_state, kernel_ms));
        waves = stats_out->waves;
    }
    while (!d->loop && (pos < rest_count || retry_count > 0)) {
        const U target = wave_target(h_state.num_cells, d->max_wave, sm_count, feedback);
        const U take_retry = std::min(retry_count, target);
        const U take_fresh = std::min(rest_count - pos, target - take_retry);
        const U wave_len = take_retry + take_fresh;
        const U leftover_retry = retry_count - take_retry;

        if (stamp > (1u << 30) - wave_len) {
            CHECK(cudaMemset(d->owners, 0, std::size_t(h_state.num_cells) * sizeof(U)));
            stamp = 0;
        }
        stamp += wave_len;

        h_state.staged_count = 0;
        h_state.dead_count = 0;
        h_state.next_retry_count = leftover_retry;
        CHECK(cudaMemcpy(d->state, &h_state, sizeof(WaveCounters), cudaMemcpyHostToDevice));

        const U fill_threads = std::max(wave_len, leftover_retry);
        // Spread small waves across SMs, one warp per block.
        constexpr U wave_block = 32;
        const U wave_blocks = (wave_len + wave_block - 1) / wave_block;
        stats_out->small_waves += wave_blocks <= stats_out->sm_count;
        stats_out->peak_wave = std::max(stats_out->peak_wave, wave_len);

        CHECK(cudaEventRecord(d->ev_begin));
        fill_wave_kernel<<<(fill_threads + block - 1) / block, block>>>(
            retry_in, retry_count, take_retry, d->remaining, pos, take_fresh, d->wave, retry_out);
        CHECK(cudaGetLastError());

        const WaveLaunch launch{wave_len, stamp, h_state.num_cells, retry_out};
        claim_resident<<<wave_blocks, wave_block>>>(
            d->sites, d->cells, d->incident, d->hints, d->wave, d->plans, d->owners,
            d->num_sites, d->fallback_hint, launch);
        CHECK(cudaGetLastError());

        resolve_and_stage<<<wave_blocks, wave_block>>>(
            d->sites, d->cells, d->wave, d->plans, d->owners, launch,
            d->capacity, d->staged_cap, d->dead_cap,
            d->state, d->staged, d->dead_slots, d->deferred);
        CHECK(cudaGetLastError());
        CHECK(cudaEventRecord(d->ev_end));
#ifdef MESHERS_CAPTURE_CONFLICTS
        const auto previous = h_state;
#endif
        CHECK(cudaMemcpy(&h_state, d->state, sizeof(WaveCounters), cudaMemcpyDeviceToHost));
#ifdef MESHERS_CAPTURE_CONFLICTS
        CHECK(capture.write(d, waves, wave_len, previous.num_cells, h_state.conflicts - previous.conflicts));
#endif
        CHECK(cudaEventElapsedTime(&dt, d->ev_begin, d->ev_end));
        kernel_ms += dt;

        if (h_state.staged_count > 0 || h_state.dead_count > 0) {
            CHECK(cudaEventRecord(d->ev_begin));
            if (h_state.staged_count > 0) {
                commit_staged_kernel<<<(h_state.staged_count + block - 1) / block, block>>>(
                    d->cells, d->incident, d->fallback_hint, d->staged, h_state.staged_count);
                CHECK(cudaGetLastError());
            }
            if (h_state.dead_count > 0) {
                mark_dead_kernel<<<(h_state.dead_count + block - 1) / block, block>>>(
                    d->cells, d->dead_slots, h_state.dead_count);
                CHECK(cudaGetLastError());
            }
            CHECK(cudaEventRecord(d->ev_end));
            CHECK(cudaEventSynchronize(d->ev_end));
            CHECK(cudaEventElapsedTime(&dt, d->ev_begin, d->ev_end));
            kernel_ms += dt;
        }

        // A shrinking wave can leave old retries in the queue. Only the
        // sites attempted this wave contribute to its measured retry rate.
        feedback = adjust_wave(wave_len, h_state.next_retry_count - leftover_retry, retry_percent);
        std::swap(retry_in, retry_out);
        pos += take_fresh;
        retry_count = h_state.next_retry_count;
        ++waves;
    }

    CHECK(cudaEventRecord(d->ev_begin));
    CHECK(cudaMemcpy(out_cells, d->cells, std::size_t(h_state.num_cells) * sizeof(Cell), cudaMemcpyDeviceToHost));
    if (h_state.deferred_count > 0) {
        CHECK(cudaMemcpy(out_deferred, d->deferred, std::size_t(h_state.deferred_count) * sizeof(U), cudaMemcpyDeviceToHost));
    }
    CHECK(cudaEventRecord(d->ev_end));
    CHECK(cudaEventSynchronize(d->ev_end));
    CHECK(cudaEventElapsedTime(&dt, d->ev_begin, d->ev_end));
    transfer_ms += dt;

    stats_out->num_cells = h_state.num_cells;
    stats_out->deferred_count = h_state.deferred_count;
    stats_out->waves = waves;
    stats_out->committed = h_state.committed;
    stats_out->conflicts = h_state.conflicts;
    stats_out->total_dead = h_state.total_dead;
    for (int k = 0; k < 5; ++k) stats_out->rejected[k] = h_state.rejected[k];
    stats_out->kernel_ms = kernel_ms;
    stats_out->transfer_ms = transfer_ms;
    stats_out->allocated_bytes = d->allocated_bytes;
    return cudaSuccess;
}
