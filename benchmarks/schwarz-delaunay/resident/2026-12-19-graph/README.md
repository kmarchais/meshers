# Scheduling Delaunay waves on the GPU

The [CUDA graph](../wave_graph.cuh) ran all 256 waves of a Schwarz P
fill without reading a single counter back to the CPU between waves.
Median time in the resident call fell by 1.2% on Schwarz P and 0.6%
on gyroid. Both paths returned the same tetrahedra. Use `--scheduler gpu`
to try the graph. The host loop remains the default. The small gain on
one laptop GPU warrants a repeat on other hardware before changing it.

## How the GPU advances a wave

The [CubeCL replay](../../conflicts/README.md) measured the cost of
waiting for two isolated kernels. Here we keep the complete native CUDA
fill, including the dependencies between insertions. The CPU still
builds the initial hull. CUDA then launches one conditional graph.

1. Choose the next width using the [existing retry rule](../2026-12-19-waves/README.md).
   Take retries first, carry any excess forward and fill spare places
   from the remaining sites. Advance the ownership stamp.
2. Discover cavities, claim cells and stage replacements. A stream
   dependency separates each phase. Commit all new cells and adjacency
   links, then retire unused cells.
3. Compute the retry fraction using only sites attempted in this wave.
   Swap the retry buffers and advance the fresh-site cursor. Repeat
   while either source still contains work.

The graph uses a fixed grid for each phase. Discovery and staging launch
enough threads for the wave cap. Threads outside the current wave exit
immediately. Commit and retirement use grid-stride loops over the counts
produced by staging. Only the scheduler and termination kernels need a
single thread each. The GPU returns final counters, cells and deferred
sites, then CPU repairs and GPU region selection run as before.

## Where the waits went

We traced one 2,528,801-site Schwarz P fill per implementation using
Nsight Systems 2026.5.2. The [trace summaries](profile.json) cover the
first fill or scheduling kernel through the final retirement or
termination kernel. Both traces span 256 waves.

| Within the traced interval | Host | GPU graph |
| --- | ---: | ---: |
| Counter copies | 511 | 0 |
| Discovery and claims (ms) | 3,736.8 | 3,801.1 |
| Resolution and staging (ms) | 782.2 | 790.5 |
| Time outside kernels (ms) | 92.3 | 5.2 |
| Total span (ms) | 4,658.5 | 4,651.3 |

The host wrote 255 and read 256 counter blocks of 52 bytes each inside
that interval. Its initial write preceded the first fill kernel. The
time outside kernels includes copies and launch gaps. We subtracted the
sum of all kernel durations from the span on the single stream.
Discovery and staging alone consumed 73 ms more in the graph trace,
offsetting much of the 87 ms reduction in gaps. A single trace cannot
separate changes in insertion order, kernel cost and profiling overhead.

## Unprofiled runs

The table shows medians and ranges in seconds. Peak host memory is
the largest process working set across three runs, including audits.
We sampled the Windows peak counter every 100 ms.

| Input | Scheduler | Resident call (s) | Hull (s) | Pass (s) | Peak host (MiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| [Schwarz P × 64](schwarz_native-4.json) | Host | 4.840 (4.807 to 4.867) | 7.171 (6.952 to 7.440) | 8.382 (8.233 to 8.718) | 5,054 |
| [Schwarz P × 64](schwarz_native-4.json) | GPU graph | 4.782 (4.745 to 4.804) | 6.962 (6.919 to 7.143) | 8.223 (8.143 to 8.274) | 5,054 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Host | 1.641 (1.634 to 1.644) | 2.811 (2.753 to 2.849) | 3.063 (2.966 to 3.091) | 1,261 |
| [Gyroid × 64](gyroid_adaptive-4.json) | GPU graph | 1.632 (1.630 to 1.641) | 2.744 (2.724 to 2.746) | 2.953 (2.943 to 2.962) | 1,262 |

On Schwarz P, the median resident call dropped by 58 ms. On gyroid
it dropped by 9 ms and the ranges overlapped. The full pass medians
fell by 1.9% and 3.6% respectively. Bootstrap, reconstruction and
region selection also varied, so the full pass differences cannot be
attributed to scheduling alone.

The median number of CPU repairs went from 268 to 244 on Schwarz P
and from 3 to 8 on gyroid. The graph added 72 bytes of explicitly
allocated device state per mesh. This excludes CUDA's internal graph
storage. The resident call took 255 to 259 waves on Schwarz P and
174 to 175 on gyroid across both schedulers.

We ran each build three times per solid in fresh release processes,
alternating which ran first. We started with the graph on gyroid and
the host on Schwarz P. The host control uses the unchanged executable
and CUDA library from [the point location study](../2026-12-19-location/README.md)
at `50ebfe74`. The intervening changes through `bff814d4` added reports
and optional capture instrumentation. Capture was off for all runs.

Device time covers the entire resident call including graph setup,
transfers and teardown. Hull time also includes CUDA initialization,
validation, CPU bootstrap, reconstruction, repairs and assembly. The pass
includes restoring node IDs and GPU region selection. Input generation,
I/O, the CPU selector check and the independent audits fall outside these
timers. The host and graph `kernel_ms` counters cover different intervals,
so we compare the common wall timer `device_seconds`.

## Correctness and scope

| Solid | Nodes | Final Tet4 | Exterior faces | Min MMG | p01 | Median |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 64 | 2,528,801 | 12,153,248 | 1,485,536 | 0.3849 | 0.5480 | 0.7632 |
| Gyroid × 64 | 566,289 | 2,229,708 | 748,192 | 0.2550 | 0.5110 | 0.7372 |

All sites were accounted for by the four seed vertices, the bootstrap,
GPU commits and CPU repairs. Relative volume change against the input
was below 2.2 × 10⁻¹³. No element scored below 0.2 and neither minimum
quality dropped below the native value by more than 10⁻¹².

Each run passed the local Delaunay predicate and incidence checks on
the hull. The GPU region selector ran without fallback. Its ordered
output matched CPU selection on the same hull. We checked every final
node, signed cell orientation, face incidence and the entire oriented
exterior in physical coordinates. The frozen cap tags and all periodic
triangle pairs matched across opposite faces. Sorting the four vertex
IDs within each Tet4 and then sorting the rows recovered the reference
SHA-256 digest on every run. Cell order and CPU repair counts can vary.

We also [checked a 42,320-site Schwarz P cell](checks.json) with retry
feedback off and targets of 10%, 75% and 99%. A bootstrap leaving only
one site finished in one wave. All six runs produced 189,896 tetrahedra.
These fixed-node checks say nothing about solver accuracy or error
against the analytic surface.

A separate [regression test](../src/main.rs) compares sorted tetrahedra
against a CPU Delaunay fill of 4,096 seeded points. It checks an odd
513-site cap, feedback on and off, retries, and tails of zero and one
site. Run it explicitly after building the CUDA benchmark.

```powershell
$src = "benchmarks/schwarz-delaunay/resident"
cargo test --locked --release --manifest-path "$src/Cargo.toml" --target-dir target graph_scheduler_matches_cpu -- --ignored
if ($LASTEXITCODE) { throw "Graph scheduler test failed" }
```

## Configuration and reproduction

On 19 December 2026 we used Windows 11 Pro x86-64 build 26300, an Intel
Core i7-12700H with 20 logical CPUs and 34,070,847,488 bytes of RAM, and
an RTX 3070 Ti Laptop GPU with 8 GiB, 46 SMs and driver 591.44. The
laptop ran on AC with Ultimate Performance active. Rust 1.99.1 release
used thin LTO. MSVC 14.44 and CUDA 13.4.59 targeted `sm_86` with
`--fmad=false`. The RTX 5090 was busy during this study.

Follow the [resident build and input instructions](../README.md#replay).
Rebuild both the Rust executable and CUDA library. Use a toolkit and
driver supporting [conditional CUDA graphs](https://docs.nvidia.com/cuda/archive/13.1.0/cuda-programming-guide/04-special-topics/cuda-graphs.html#conditional-graph-nodes).
A conflict-capture build supports the host loop only. An unavailable
graph returns an error. Omitting `--scheduler` selects `host`.

The [fixed inputs](../2026-12-19-hull/README.md) use four repeats per
axis, shuffle seed 3179 and FP64 geometry on the same 2⁻⁴⁰ grid. The
benchmark requested four workers. Repairs used a four-thread pool
on Schwarz P and the serial path on gyroid. The untimed CPU selector
uses four workers for face sorting. We set the bootstrap to 16,384
insertions after the four seed vertices and the retry target to 75%.
The defaults remain 2,048 and feedback off.

```powershell
$app = "target/release/resident.exe"
foreach ($scheduler in "host", "gpu") {
    $options = @("--scheduler", $scheduler, "--bootstrap", 16384, "--retry-percent", 75)
    & $app target/resident-commit/schwarz_native-4 cuda-regions 4 65536 audit @options
    if ($LASTEXITCODE) { throw "Schwarz P audit failed with the $scheduler scheduler" }
    & $app target/resident-commit/gyroid_adaptive-4 cuda-regions 4 35393 audit @options
    if ($LASTEXITCODE) { throw "Gyroid audit failed with the $scheduler scheduler" }
}
```

For the historical control use the pinned host build without the
`--scheduler` pair. Save outputs before the next fill overwrites them.
For a separate trace, replace `audit` with `skip` and prefix the command
with `nsys profile --sample=none --cpuctxsw=none --trace=cuda,nvtx --cuda-graph-trace=node --export=sqlite`.
