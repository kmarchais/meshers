// The host and graph use the same feedback rule and the same cavity kernels.
// Keep the host scheduler available on toolkits without conditional graphs.
#if CUDART_VERSION >= 12040 && !defined(MESHERS_CAPTURE_CONFLICTS)

struct WaveLoop {
    WaveLaunch launch;
    U* retry_in;
    U pos, retries, take_retry, take_fresh, feedback;
    U waves, small_waves, peak;
    bool clear_owners;
};

API int enable_device_schedule(ResidentDevice* d) {
    if (!d || d->loop) return cudaErrorInvalidValue;
    CHECK(cudaMalloc(&d->loop, sizeof(WaveLoop)));
    d->allocated_bytes += sizeof(WaveLoop);
    return cudaSuccess;
}

__global__ void schedule_wave(WaveLoop* q, WaveCounters* state, U rest, U cap, U sms) {
    auto& w = q->launch;
    w.num_cells = state->num_cells;
    const U target = wave_target(w.num_cells, cap, sms, q->feedback);
    q->retries = state->next_retry_count;
    q->take_retry = min(q->retries, target);
    q->take_fresh = min(rest - q->pos, target - q->take_retry);
    w.count = q->take_retry + q->take_fresh;
    q->clear_owners = w.stamp > (1u << 30) - w.count;
    w.stamp = (q->clear_owners ? 0u : w.stamp) + w.count;
    q->small_waves += (w.count + 31) / 32 <= sms;
    q->peak = max(q->peak, w.count);
    state->staged_count = 0;
    state->dead_count = 0;
    state->next_retry_count = q->retries - q->take_retry;
}

__global__ void fill_wave_graph(const WaveLoop* q, const U* remaining, U* wave, U* owners) {
    // At most one retry per attempted site. Even a shrinking wave leaves
    // at most max_wave sites in retry_out, including its carried prefix.
    fill_site(q->retry_in, q->retries, q->take_retry, remaining, q->pos, q->take_fresh,
              wave, q->launch.retry_out);
    if (q->clear_owners) {
        for (U i = blockIdx.x * blockDim.x + threadIdx.x; i < q->launch.num_cells;
             i += gridDim.x * blockDim.x) owners[i] = 0;
    }
}

__global__ void commit_staged_graph(Cell* cells, U* incident, U* hint, const Staged* staged,
                                    const WaveCounters* state) {
    for (U k = blockIdx.x * blockDim.x + threadIdx.x; k < state->staged_count;
         k += gridDim.x * blockDim.x) commit_cell(cells, incident, hint, staged, k);
}

__global__ void mark_dead_graph(Cell* cells, const U* slots, const WaveCounters* state) {
    for (U k = blockIdx.x * blockDim.x + threadIdx.x; k < state->dead_count;
         k += gridDim.x * blockDim.x) mark_dead(cells, slots, k);
}

__global__ void finish_wave(WaveLoop* q, const WaveCounters* state, U rest, U percent,
                            cudaGraphConditionalHandle handle) {
    const U carried = q->retries - q->take_retry;
    q->feedback = adjust_wave(q->launch.count, state->next_retry_count - carried, percent);
    U* old = q->retry_in;
    q->retry_in = q->launch.retry_out;
    q->launch.retry_out = old;
    q->pos += q->take_fresh;
    ++q->waves;
    cudaGraphSetConditional(handle, q->pos < rest || state->next_retry_count != 0);
}

struct WaveGraph {
    cudaGraph_t graph{};
    cudaGraphExec_t exec{};
    cudaStream_t stream{};
    ~WaveGraph() {
        if (exec) cudaGraphExecDestroy(exec);
        if (graph) cudaGraphDestroy(graph);
        if (stream) cudaStreamDestroy(stream);
    }
};

static cudaError_t run_wave_graph(ResidentDevice* d, U rest, U percent, ResidentStats& stats,
                                  WaveCounters& state, float& kernel_ms) {
    WaveLoop q{};
    q.retry_in = d->retry_a;
    q.launch.retry_out = d->retry_b;
    WaveGraph g;
    CHECK(cudaStreamCreateWithFlags(&g.stream, cudaStreamNonBlocking));
    CHECK(cudaMemcpyAsync(d->loop, &q, sizeof(q), cudaMemcpyHostToDevice, g.stream));
    CHECK(cudaGraphCreate(&g.graph, 0));
    cudaGraphConditionalHandle handle{};
    CHECK(cudaGraphConditionalHandleCreate(&handle, g.graph, 1, cudaGraphCondAssignDefault));
    cudaGraphNodeParams params{};
    params.type = cudaGraphNodeTypeConditional;
    params.conditional.handle = handle;
    params.conditional.type = cudaGraphCondTypeWhile;
    params.conditional.size = 1;
    cudaGraphNode_t loop{};
#if CUDART_VERSION >= 13000
    CHECK(cudaGraphAddNode(&loop, g.graph, nullptr, nullptr, 0, &params));
#else
    CHECK(cudaGraphAddNode(&loop, g.graph, nullptr, 0, &params));
#endif

    // Capture dependencies in one stream so every adjacency write
    // completes before the next wave reads the updated mesh.
    cudaGraph_t body = params.conditional.phGraph_out[0];
    CHECK(cudaStreamBeginCaptureToGraph(g.stream, body, nullptr, nullptr, 0,
                                         cudaStreamCaptureModeThreadLocal));
    const U blocks = (d->max_wave + block - 1) / block;
    const U warps = (d->max_wave + 31) / 32;
    const WaveLaunch* args = &d->loop->launch;
    schedule_wave<<<1, 1, 0, g.stream>>>(d->loop, d->state, rest, d->max_wave, stats.sm_count);
    fill_wave_graph<<<blocks, block, 0, g.stream>>>(d->loop, d->remaining, d->wave, d->owners);
    claim_resident<<<warps, 32, 0, g.stream>>>(
        d->sites, d->cells, d->incident, d->hints, d->wave, d->plans, d->owners,
        d->num_sites, d->fallback_hint, args);
    resolve_and_stage<<<warps, 32, 0, g.stream>>>(
        d->sites, d->cells, d->wave, d->plans, d->owners, args,
        d->capacity, d->staged_cap, d->dead_cap, d->state, d->staged, d->dead_slots, d->deferred);
    commit_staged_graph<<<stats.sm_count * 16, block, 0, g.stream>>>(
        d->cells, d->incident, d->fallback_hint, d->staged, d->state);
    mark_dead_graph<<<stats.sm_count, block, 0, g.stream>>>(d->cells, d->dead_slots, d->state);
    finish_wave<<<1, 1, 0, g.stream>>>(d->loop, d->state, rest, percent, handle);
    const auto launch_error = cudaGetLastError();
    CHECK(cudaStreamEndCapture(g.stream, &body));
    CHECK(launch_error);
    CHECK(cudaGraphInstantiate(&g.exec, g.graph, 0));
    CHECK(cudaEventRecord(d->ev_begin, g.stream));
    CHECK(cudaGraphLaunch(g.exec, g.stream));
    CHECK(cudaEventRecord(d->ev_end, g.stream));
    CHECK(cudaEventSynchronize(d->ev_end));
    float ms = 0;
    CHECK(cudaEventElapsedTime(&ms, d->ev_begin, d->ev_end));
    kernel_ms += ms;

    CHECK(cudaMemcpy(&q, d->loop, sizeof(q), cudaMemcpyDeviceToHost));
    CHECK(cudaMemcpy(&state, d->state, sizeof(state), cudaMemcpyDeviceToHost));
    if (q.pos != rest || state.next_retry_count || state.committed + state.deferred_count != rest)
        return cudaErrorInvalidValue;
    stats.waves = q.waves;
    stats.small_waves = q.small_waves;
    stats.peak_wave = q.peak;
    return cudaSuccess;
}

#else
API int enable_device_schedule(ResidentDevice*) { return cudaErrorNotSupported; }
static cudaError_t run_wave_graph(ResidentDevice*, U, U, ResidentStats&, WaveCounters&, float&) {
    return cudaErrorNotSupported;
}
#endif
