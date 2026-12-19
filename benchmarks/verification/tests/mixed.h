__device__ float lift32(Vec32 p) {
    return p.x*p.x + p.y*p.y + p.z*p.z;
}

__device__ int fast_sphere(double3 pa, double3 pb, double3 pc, double3 pd) {
    const double size = fmax(fmax(maxabs(pa), maxabs(pb)), fmax(maxabs(pc), maxabs(pd)));
    const double scale = rescale(size);
    const auto a = narrow(pa, scale), b = narrow(pb, scale);
    const auto c = narrow(pc, scale), d = narrow(pd, scale);
    const float v = lift32(a)*det32(b,c,d) - lift32(b)*det32(a,c,d)
                  + lift32(c)*det32(a,b,d) - lift32(d)*det32(a,b,c);
#ifdef UNIFORM_LIMIT
    constexpr float limit = 0x1p-14f;
#else
    // Test the maximum before narrowing. Every endpoint is exactly representable.
    const double u = size * scale;
    const float limit = /* BOUNDS */ 0x1p-14f;
#endif
    return v > limit ? 1 : (v < -limit ? -1 : 0);
}
