// A resident, read-only snapshot for each batch. Rust publishes changes between
// batches, including both ends of every modified adjacency link.
#include <cuda_runtime.h>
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
