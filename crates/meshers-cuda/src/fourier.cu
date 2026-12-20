// One sample per thread. Every thread walks the same Fourier coefficients.
#include <cuda_runtime.h>
#include <new>

struct Buffers {
    double *modes = nullptr, *xyz = nullptr, *values = nullptr;
    int count = 0, device = 0;
    ~Buffers() {
        if (values) cudaFree(values);
        if (xyz) cudaFree(xyz);
        if (modes) cudaFree(modes);
    }
};

__global__ void evaluate(const double* xyz, int n, const double* modes, int count, double* out) {
    const int i = blockDim.x * blockIdx.x + threadIdx.x;
    if (i >= n) return;
    const double x=xyz[3*i], y=xyz[3*i+1], z=xyz[3*i+2];
    double sum=0;
    for (int j=0; j<count; ++j) {
        const double* m=modes+5*j;
        sum += m[4]*sin(m[0]*x + m[1]*y + m[2]*z + m[3]);
    }
    out[i]=sum;
}

extern "C" int meshers_fourier_create(const double* modes, int count, int capacity, Buffers** result) {
    Buffers* b = new(std::nothrow) Buffers();
    if (!b) return cudaErrorMemoryAllocation;
    b->count=count;
    const size_t bytes=sizeof(double)*5*count;
    cudaError_t e=cudaGetDevice(&b->device);
    if (!e) e=cudaMalloc(&b->modes,bytes);
    if (!e) e=cudaMalloc(&b->xyz,sizeof(double)*3*capacity);
    if (!e) e=cudaMalloc(&b->values,sizeof(double)*capacity);
    if (!e) e=cudaMemcpy(b->modes,modes,bytes,cudaMemcpyHostToDevice);
    if (e) { delete b; return e; }
    *result=b;
    return 0;
}

// A Rust field can be called or dropped on a different worker thread.
struct SelectDevice {
    int previous=-1;
    cudaError_t error;
    explicit SelectDevice(int id) {
        error=cudaGetDevice(&previous);
        if (!error && previous!=id) error=cudaSetDevice(id);
    }
    ~SelectDevice(){ if (previous>=0) cudaSetDevice(previous); }
};
extern "C" int meshers_fourier_sample(Buffers* b, const double* xyz, int n, double* out) {
    SelectDevice device(b->device);
    if (device.error) return device.error;
    cudaError_t e=cudaMemcpy(b->xyz,xyz,sizeof(double)*3*n,cudaMemcpyHostToDevice);
    if (e) return e;
    evaluate<<<(n+127)/128,128>>>(b->xyz,n,b->modes,b->count,b->values);
    e=cudaGetLastError();
    if (e) return e;
    return cudaMemcpy(out,b->values,sizeof(double)*n,cudaMemcpyDeviceToHost);
}
extern "C" void meshers_fourier_drop(Buffers* b) {
    SelectDevice device(b->device);
    delete b;
}
