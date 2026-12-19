// The integer parts of claim_resident and resolve_and_stage, split out for
// replay. Both implementations read the same already discovered plans.
using U = unsigned;
constexpr U mask = (1u << 28) - 1;
struct Plan { U count, record[96]; };
struct Cell { U vertex[4], next[4]; };

extern "C" __global__ void claim(const Plan* plans, U* owner, U count, U stamp) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    const Plan& plan = plans[i];
    for (U j = 0; j < plan.count; ++j) {
        atomicMax(owner + (plan.record[j] & mask), stamp - i);
    }
}

extern "C" __global__ void resolve(const Plan* plans, const Cell* mesh, const U* owner,
                                    U* result, U count, U stamp) {
    const U i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= count) return;
    const Plan& plan = plans[i];
    if (!plan.count) {
        result[i] = 0;
        return;
    }
    const U mine = stamp - i;
    for (U j = 0; j < plan.count; ++j) {
        const U rec = plan.record[j], id = rec & mask;
        if (owner[id] > mine) {
            result[i] = 1;
            return;
        }
        const Cell t = mesh[id];
        for (U f = 0; f < 4; ++f) {
            if ((rec & (1u << (28 + f))) && owner[t.next[f]] > mine) {
                result[i] = 1;
                return;
            }
        }
    }
    result[i] = 2;
}
