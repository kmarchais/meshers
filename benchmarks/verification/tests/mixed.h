// Input differences are exact grid integers with magnitude at most 2^53.
// Compile with contraction and flush-to-zero disabled, as in the Gappa model.
struct Vec32 { float x, y, z; };

__device__ double rescale(double s) {
    // frexp(0) sets exponent to zero. A zero determinant always falls back.
    int exponent;
    frexp(s, &exponent);
    return ldexp(1.0, -exponent);
}

__device__ Vec32 narrow(double3 p, double scale) {
    return {float(p.x * scale), float(p.y * scale), float(p.z * scale)};
}

__device__ float lift32(Vec32 p) {
    return p.x*p.x + p.y*p.y + p.z*p.z;
}

__device__ float det32(Vec32 a, Vec32 b, Vec32 c) {
    return a.x*(b.y*c.z-b.z*c.y) + a.y*(b.z*c.x-b.x*c.z) + a.z*(b.x*c.y-b.y*c.x);
}

// A zero here means undecided, including for an exactly coplanar face.
__device__ int fast_orient(double3 a, double3 b, double3 c) {
    const double scale = rescale(fmax(maxabs(a), fmax(maxabs(b), maxabs(c))));
    const float o = det32(narrow(a, scale), narrow(b, scale), narrow(c, scale));
    constexpr float limit = 0x1p-18f;
    return o > limit ? 1 : (o < -limit ? -1 : 0);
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
