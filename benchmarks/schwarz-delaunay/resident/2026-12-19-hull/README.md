# Where the CUDA Delaunay hull spends its time

On the 2,528,801-node Schwarz P mesh, two CPU changes cut the median
hull time from 6.07 s to 2.73 s. The full Delaunay pass with GPU region
selection fell from 6.76 s to 3.35 s. On the 566,289-node gyroid, which
we held out of tuning, the pass fell from 1.67 s to 1.29 s. The CUDA
wave loop now takes 1.56 s of the 2.73 s Schwarz P hull build.

## Fixed-node measurements

| Input | Build | Hull (s) | Pass (s) | Pass speedup | Peak host (MiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| [Schwarz P × 64](schwarz_native-4.json) | Original | 6.068 (5.807 to 6.283) | 6.759 (6.415 to 6.929) | 1.00× | 5,196 |
| [Schwarz P × 64](schwarz_native-4.json) | New assembly | 3.519 (3.481 to 3.778) | 4.159 (4.026 to 4.368) | 1.63× | 5,072 |
| [Schwarz P × 64](schwarz_native-4.json) | Both changes | 2.734 (2.732 to 2.753) | 3.348 (3.347 to 3.447) | 2.02× | 5,071 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Original | 1.559 (1.525 to 1.586) | 1.674 (1.633 to 1.692) | 1.00× | 1,308 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Both changes | 1.184 (1.183 to 1.186) | 1.291 (1.290 to 1.298) | 1.30× | 1,278 |

Times are medians with the range of three fresh release processes per
build and input. We rotated the order on Schwarz P and reversed it each
round on gyroid. We used the same CUDA DLL throughout. We timed each
unprofiled pass from CUDA initialization through region selection, including
the CPU work and transfers. Input generation, point-location hints, file
I/O and audits ran outside the clock. Process memory includes the audits.

Without audits, peak process working set dropped from 2,646 MiB to
2,521 MiB on Schwarz P. We sampled the Windows peak counter every 25 ms
in two additional runs per build, reversing the order in round two.
All four produced the same cell set. These measurements include writing
the output arrays. Explicit device buffers stayed at 1.26 GiB during
the hull build and 5.74 GiB during region selection. The two stages
allocate their buffers at different times.

The original executable comes from `8be2ce33`. The middle build at
`6d5623b3` changes final assembly and adds the timers. The last build at
`2df6a9a1` also changes the duplicate check. Only the experimental
resident path uses these optimizations. All trials use GPU region selection
and double precision. The driver requests four CPU workers. The engine
creates a four-thread Rayon pool for more than 32 deferred insertions and
repairs smaller batches serially. Schwarz P used the pool on every run.
Gyroid deferred 3 to 22 sites and always used serial repairs.

### Where the hull time went

The original timers omitted validation and assembly. A separate
run of the original algorithm with just the new timers measured 6.143 s
for the hull. Validation took 0.950 s, the device phase took 1.581 s and
the final assembly took 2.634 s. This diagnostic explains where to look.
The interleaved runs above measure the gain.

| Input | Build | Init (ms) | Validate | Bootstrap | Device | Reconstruct | Repair | Finish |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 64 | New assembly | 141.1 | 815.0 | 51.9 | 1557.1 | 436.9 | 285.9 | 324.8 |
| Schwarz P × 64 | Both changes | 135.1 | 136.3 | 51.0 | 1555.6 | 457.1 | 41.2 | 376.2 |
| Gyroid × 64 | Both changes | 118.8 | 23.4 | 22.2 | 843.4 | 95.6 | 0.2 | 76.4 |

All stages are in milliseconds. Each column has its own median. Device
time covers the complete wave loop with transfers and host waits. After
the download, the CPU rebuilds adjacency and repairs deferred sites. Finish
collects the ordered finite tetrahedra and the oriented convex hull shell.
Timer boundaries exclude small cleanup costs.

Schwarz P validation fell from 815 ms to 136 ms between the last two
builds. Assembly itself rose from 325 ms to 376 ms. Exact repairs varied
from 23 ms to 498 ms across the nine runs, with a higher median in the
original build. The number of deferred sites and the paths taken through
the hull vary with GPU commit order. The total speedup includes this
variation. We did not change the repair algorithm.

The [resident implementation](../../../../crates/meshers-core/src/delaunay/parallel/resident.rs)
now reads the boundary from the exterior cells. Each exterior cell links
to one finite cell. Following the reciprocal link gives the original
vertex cycle of that face. On Schwarz P × 64 this visits 233,728 boundary
links in place of probing four neighbors of 16,306,624 finite cells.
The CPU numbers live GPU slots in order as it decodes them. Surviving
cells therefore arrive in order. Only cells made by CPU repairs need
sorting, even if they reuse early slots.

Duplicate detection uses a preallocated hash set. It compares all three
coordinate bit patterns after mapping both signs of zero to the same key.
The set never determines point order. The shared validator still checks
finite values and coordinate bounds. The device code, geometric
predicates, wave policy and region quality threshold are unchanged.

## Nsight Systems

The [profile summaries](profiles.json) come from separate Schwarz P × 64
runs. In the baseline `Resident fill` range, 809 ms elapsed before the
first CUDA API call. The calls spanned 1,586 ms. Another 3,124 ms elapsed
after the last one. This range excludes device initialization. The new
`Resident waves` range encloses the Rust call into CUDA.

| Schwarz P × 64 | Before first CUDA call (ms) | First to last call (ms) | After last call (ms) | Resident fill (ms) |
| --- | ---: | ---: | ---: | ---: |
| Original | 808.5 | 1,585.6 | 3,123.6 | 5,517.8 |
| Both changes | 181.4 | 1,585.8 | 905.2 | 2,672.4 |

The CUDA interval changed by less than a millisecond between these traces.
In the updated trace discovery still takes 1,000 ms and staging takes
344 ms. Both builds spend about 45% of that time in small launches.

The baseline recorded 1,501 ms inside synchronous copy calls. GPU copy
activity took 138 ms, including 529.6 MB back to the CPU. The host calls
wait for kernels and overlap their execution. Adding their duration to
kernel time would count much of the same interval twice.

## Which GPU work to try next

Discovery and claims took 1,001 ms across 362 waves in the original trace.
Conflict resolution and replacement staging took 339 ms. Publishing
replacements took 18 ms. Each discovery block has one warp.

| Blocks per launch | Waves | Threads launched | Discovery (ms) | Staging (ms) |
| --- | ---: | ---: | ---: | ---: |
| 1 to 32 | 129 | 55,456 | 232.7 | 91.9 |
| 33 to 170 | 87 | 229,472 | 199.8 | 77.4 |
| 171 to 512 | 58 | 575,552 | 140.8 | 56.2 |
| 513 to 2,048 | 88 | 3,583,616 | 427.8 | 113.3 |

The RTX 5090 has 170 streaming multiprocessors. Waves with at most one
block per multiprocessor consumed 45% of discovery and staging time for
6.4% of launched threads. Those counts include padding and retries.
A larger CPU seed or a different early wave size could reduce the number
of small launches. Test both against the total pass time, tracking extra
conflicts and CPU repairs. A change to insertion order also needs a fresh
Delaunay and solid audit.

Nsight Compute sampled wave 321 of the original build. Both kernels ran
1,443 blocks of 32 threads, with 64 registers per thread. Discovery
reached 16.05% occupancy and used 2.94% of issue slots. Its FP64 pipeline
reached about 70% utilization, with DRAM throughput at 1.55% of peak.
Staging reached 14.90% occupancy, used 5.71% of issue slots and reached
14.67% of peak DRAM throughput. These counters describe one large wave.
Each kernel replayed 21 times with uncontrolled clocks and caches.
The Systems trace supplies the kernel times. To reproduce the grouping,
filter kernel records to the `Resident fill` NVTX range. Group
`claim_resident` and `resolve_and_stage` by grid size in X and sum their
device durations separately. Count launched threads only for discovery,
multiplying each grid size by its block size.

## Mesh checks

All 15 timed runs passed the mesh checks. On each hull, GPU selection
matched CPU selection cell for cell in order without falling back to the
CPU. Each input produced the same set of Tet4 cells across independent
fills and matched the previous study. We compared the canonical digest
described in the [region study](../2026-12-19-regions/#correctness) because
the order of independent GPU fills can differ.

A unit test compares assembly with the original routine on identical
repaired hulls, including a reused slot, interior sites and changes to
the exterior. It compares all cell indices in order and the full oriented
boundary map. A separate test checks signed zeros, duplicate points,
nonfinite values and the coordinate cutoffs against the original validator.

| Input | Hull Tet4 | Hull faces | Final Tet4 | Exterior triangles | Min MMG | p01 | Median | Max. relative volume change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 64 | 16,306,624 | 233,728 | 12,153,248 | 1,485,536 | 0.3849 | 0.5480 | 0.7632 | 2.1e-13 |
| Gyroid × 64 | 3,940,068 | 47,744 | 2,229,708 | 748,192 | 0.2550 | 0.5110 | 0.7372 | 4.5e-14 |

We rechecked the cap labels and opposite periodic triangles for both inputs.
We verified input digests for node order, coordinates, native cells,
oriented skin, cap labels, periodic pairs and hints against the
[region study](../2026-12-19-regions/). The native unit cells repeat four
times along each axis. Each run checked every tetrahedron for orientation
and verified local Delaunay predicates on the conditioned 2⁻⁴⁰ grid.
The final solid audit used the original physical coordinates and checked
all nodes, interior incidence, oriented exterior, quality and volume.
We required the same boundary, no loss of minimum quality within 1e-12,
no MMG score below 0.2 and relative volume change at most 1e-9.
This experiment measures the extra Delaunay pass on a fixed mesh. It
does not measure wall approximation or FEA error.

## Replay

Follow the [build and input instructions](../README.md#replay) for each
revision. Keep the executable from each build with a copy of the same
CUDA DLL. Use the same frozen inputs and save the outputs after each
invocation. Run the following commands from the repository root.
Use the first command for timing and audits. Use the others separately.

```powershell
$app = "target/release/resident.exe"
$case = "target/resident-commit/schwarz_native-4"
& $app $case cuda-regions 4 65536 audit
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none --export=sqlite -o target/hull $app $case cuda-regions 4 65536 skip
ncu --clock-control none --cache-control none --set detailed --kernel-name "regex:claim_resident|resolve_and_stage" --launch-skip 640 --launch-count 2 -o target/wave321 $app $case cuda-regions 4 65536 skip
```

For gyroid use `gyroid_adaptive-4` and a wave limit of 35,393. Both
inputs use shuffle seed 3179, 2,048 initial CPU insertions and one
numerical thread outside the explicit worker pools.

We ran the study on 19 December 2026 on one Core Ultra 9 285K with
24 logical CPUs and 68,062,457,856 bytes of RAM, Windows 11 Pro x86-64
build 26200, RTX 5090 with 32 GB and driver 621.40. Rust 1.99.1 release
with thin LTO, MSVC 14.44, CUDA 13.5.37 targeting sm_120 with fused
multiply-add disabled, Nsight Systems 2026.5.2 and Nsight Compute 2026.4.1.
