// Diagnostic build only. Plans and adjacency are still immutable before commit.
#include <fstream>
#include <string>
#include <vector>

struct ConflictCapture {
    U sample = 0;

    cudaError_t write(ResidentDevice* device, U wave, U count, U slots, U conflicts) {
        constexpr U thresholds[] = {1, 8192, 16384, 65536};
        if (sample >= 4 || count < thresholds[sample]) return cudaSuccess;

        std::vector<ResidentPlan> plans(count);
        std::vector<Cell> mesh(slots);
        CHECK(cudaMemcpy(plans.data(), device->plans, count * sizeof(ResidentPlan), cudaMemcpyDeviceToHost));
        CHECK(cudaMemcpy(mesh.data(), device->cells, slots * sizeof(Cell), cudaMemcpyDeviceToHost));

        // Save only live records, retaining the original slot numbers and face order.
        std::vector<U> words = {1, wave, count, slots, conflicts};
        for (const auto& plan : plans) {
            words.push_back(plan.count);
            for (U j = 0; j < plan.count; ++j) {
                const U rec = plan.record[j];
                const auto& cell = mesh.at(rec & mask);
                words.push_back(rec);
                for (U neighbour : cell.next) words.push_back(neighbour);
            }
        }
        std::ofstream out("conflicts-" + std::to_string(sample++) + ".bin", std::ios::binary);
        out.write(reinterpret_cast<const char*>(words.data()), words.size() * sizeof(U));
        out.close();
        return out ? cudaSuccess : cudaErrorUnknown;
    }
};
