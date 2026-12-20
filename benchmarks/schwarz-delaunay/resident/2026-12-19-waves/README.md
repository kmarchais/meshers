# CPU bootstrap size and adaptive CUDA waves

A 16,384-site bootstrap reduced the Schwarz P × 64 pass from 3.412 s to
3.252 s. Adding feedback shortened the GPU loop but produced a wider
range of pass times, with a median of 3.281 s. On gyroid × 64, both
changes together gave the fastest median, 1.122 s compared with 1.282 s
originally. We kept both options off by default. These measurements cover
two repeated geometries on one GPU.

## What changed

The [resident engine](../../../../crates/meshers-core/src/delaunay/parallel/resident.rs)
starts from four noncoplanar vertices. It inserts an ordered prefix of
sites on one CPU thread before handing the mesh to CUDA. The new
`--bootstrap` option sets that prefix length. Hints, insertion order
within the prefix and exact CPU predicates stay the same. The executable
requires some work to remain for the GPU.

The [CUDA wave loop](../cavities.cu) still starts with one site per 192
cell slots, clamped to at least 256 and at most the input's wave limit.
The loop processes retries first. When `--retry-percent` is nonzero it
also uses the fraction of attempts sent back to the retry queue in the
last wave. Retries that never entered that wave do not count.

- Below the requested percentage by more than three percentage points,
  increase the most recent width by one eighth.
- Above it by more than three points, decrease the width by one eighth.
- Within that band keep the width.

The original schedule sets a floor. Feedback can raise the target as far
as two warps per streaming multiprocessor, 10,880 sites on this RTX 5090.
The original schedule takes over when it exceeds that size. The input's
maximum always applies. The controller reads the existing wave counters
on the host without an extra device transfer. A target of 75 applies to
the adaptive part of the schedule. The retry rate over the whole hull
can be much lower.

## Choosing the settings

We screened 15 settings on Schwarz P × 64 with eight interleaved
original runs. The [screening records](screening.json) include both series, the
slower settings and the separate Nsight Systems profiles. We used the
sum of CPU bootstrap and device time to select settings for full audits.
The screening runs omitted audits. They do not enter the comparisons below.

With feedback off, that sum was 1.581 s at 2,048 sites, 1.495 s at 8,192
and 1.450 s at 16,384. At 32,768 it rose to 1.503 s. At 65,536 the CPU
took 573 ms and the GPU phase took 1,073 ms. The lowest observed sum
with feedback was 1.407 s at 16,384 sites and a 75% target. The 55%
target at that size took 1.428 s. Single observations cannot establish
a precise optimum.

## Interleaved measurements

We used the original executable and DLL from `3bcda5c3` as the control.
The three experiments used the same updated executable and DLL from
`1a8028ef`.

| Schedule | Ordered CPU insertions | Retry target |
| --- | ---: | ---: |
| Original | 2,048 | Off |
| Larger bootstrap | 16,384 | Off |
| Feedback | 2,048 | 75% |
| Both | 16,384 | 75% |

Each row below gives the median of three fresh unprofiled release
processes. We rotated the starting schedule after each round. The ranges
show the fastest and slowest passes. We tuned on Schwarz P × 64 with
2,528,801 nodes. We held out gyroid × 64 with 566,289 nodes.

| Input | Schedule | Hull (s) | Pass (s) | Pass speedup | Peak host (MiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| [Schwarz P × 64](schwarz_native-4.json) | Original | 2.776 | 3.412 (3.344 to 3.690) | 1.00× | 5,071 |
| [Schwarz P × 64](schwarz_native-4.json) | Larger bootstrap | 2.667 | 3.252 (3.204 to 3.258) | 1.05× | 5,071 |
| [Schwarz P × 64](schwarz_native-4.json) | Feedback | 2.727 | 3.346 (3.323 to 3.563) | 1.02× | 5,071 |
| [Schwarz P × 64](schwarz_native-4.json) | Both | 2.663 | 3.281 (3.095 to 3.613) | 1.04× | 5,071 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Original | 1.173 | 1.282 (1.276 to 1.293) | 1.00× | 1,278 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Larger bootstrap | 1.058 | 1.164 (1.152 to 1.169) | 1.10× | 1,278 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Feedback | 1.111 | 1.220 (1.176 to 1.221) | 1.05× | 1,279 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Both | 1.014 | 1.122 (1.105 to 1.126) | 1.14× | 1,278 |

The hull timer covers CUDA initialization, validation, CPU bootstrap,
device work, reconstruction, CPU repairs and final assembly. The pass
also restores node IDs and selects regions on the GPU. Input generation,
k-d tree hints, file I/O and mesh audits fall outside both timers.
Peak host memory includes verification and the CPU selector replay.
Explicit GPU allocations for hull construction stayed at 1.26 GiB on
Schwarz P and 0.33 GiB on gyroid. The separate GPU selector required
5.74 GiB and 1.25 GiB respectively.

### Wave counts and cost

| Input | Schedule | Bootstrap (ms) | Device (ms) | Sum (ms) | Waves | Small waves | Conflicts | Deferred sites | CPU repairs (ms) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 64 | Original | 54 | 1,544 | 1,597 | 361 | n/a | 1,912,521 | 246 | 27.0 |
| Schwarz P × 64 | Larger bootstrap | 152 | 1,298 | 1,453 | 267 | 122 | 1,893,365 | 290 | 75.3 |
| Schwarz P × 64 | Feedback | 52 | 1,460 | 1,512 | 312 | 132 | 2,255,109 | 223 | 116.8 |
| Schwarz P × 64 | Both | 150 | 1,253 | 1,406 | 236 | 55 | 2,207,233 | 157 | 217.3 |
| Gyroid × 64 | Original | 22 | 833 | 854 | 283 | n/a | 488,408 | 9 | 0.2 |
| Gyroid × 64 | Larger bootstrap | 123 | 617 | 739 | 187 | 118 | 473,730 | 4 | 0.2 |
| Gyroid × 64 | Feedback | 22 | 766 | 788 | 237 | 135 | 815,577 | 4 | 0.1 |
| Gyroid × 64 | Both | 122 | 565 | 688 | 158 | 56 | 768,744 | 3 | 0.1 |

The sum column uses each run's bootstrap plus device time before taking
the median. Device time includes host waits and transfers. Small waves
launch at most 170 blocks of 32 threads each. The original executable
did not record their count. Conflicts count retries, so one site can
contribute more than once. Deferred sites require adaptive CPU predicates.

On Schwarz P, the larger bootstrap saved 246 ms in the device phase and
added 98 ms in CPU startup. With both changes, the median sum fell a
further 47 ms, but conflict retries rose from 1.89 million to 2.21 million.
CPU repairs took 9 to 360 ms with both changes. The original build also
spent 595 ms between hull and selection in round two, including node ID
restoration, compared with 313 ms in round one. We kept both outliers. The observed 29 ms difference between the
two best pass medians is small compared with that variation.

Gyroid incurred at most 14 deferred sites per run. Its median CPU repair
time stayed below one millisecond. Both changes reduced its median wave
count from 283 to 158 despite increasing total conflict retries from
488,408 to 768,744. The combined schedule's full pass was faster than
the original in every round.

### One search can dominate the repair time

In a separate diagnostic build, three of six Schwarz P runs spent
3.3 to 4.4 ms on all repairs. In each of the other three runs a single
point search scanned 1.55 to 2.74 million cell slots, taking 158 to
287 ms. That one scan accounted for over 97% of the repair time in each
slow run. Both the original schedule and the combined schedule triggered
this path. Six observations do not establish which schedule triggers it
more often.

We used the same updated executable source for both schedules with
timers around the linear search in
[`Hull::locate`](../../../../crates/meshers-core/src/delaunay/parallel.rs).
After the adjacency walk stops or reaches its limit of 256 steps, the
search checks live cells in slot order until it finds a conflict. We
recorded wall time and the returned index plus one, counting only calls
during deferred CPU insertions. These [diagnostics](scans.json) used
`skip` and are separate from the timed comparison. Next, try restarting
the walk from another nearby incident cell before the linear search.
Keep the exact predicates and the exhaustive search as a last resort.

## Nsight Systems

Separate Schwarz P × 64 traces show which launches changed. Both runs
used `cuda-regions` without audits. We grouped discovery and staging
by the number of blocks in each launch. Each row sums GPU durations
for those two kernels only.

| Blocks per wave | Original waves | Both changes | Original (ms) | Both changes (ms) |
| --- | ---: | ---: | ---: | ---: |
| 1 to 32 | 130 | 11 | 323.8 | 20.8 |
| 33 to 170 | 88 | 46 | 276.2 | 153.0 |
| 171 to 512 | 57 | 92 | 191.9 | 342.0 |
| 513 to 2,048 | 88 | 88 | 534.2 | 544.7 |

For waves up to 170 blocks, discovery and staging fell from 600 ms to
174 ms. The larger launches absorbed some of the savings. The entire
`Resident waves` range fell from 1,578 ms to 1,268 ms. In this pair of
traces the enclosing `Resident fill` range rose from 2,759 ms to 3,050 ms.
The unprofiled runs measure how much of the gain survives across complete
passes.

## Mesh checks

All 24 timed runs passed. Each input produced one final set of tetrahedra
across the four schedules and the previous study. We compared canonical
connectivity digests as described in the [selector study](../2026-12-19-regions/#correctness).
Cell order varied between independent GPU fills. On each individual hull,
the ordered GPU selector output and count of removed cells matched an
untimed CPU replay. No run fell back to the CPU selector.

Before the screen, a 42,320-node Schwarz P cell passed the same hull and
solid audits with the original schedule, an 8,192-site bootstrap, and an
8,192-site bootstrap with a 70% retry target. The resident engine tests
cover default, larger and oversized CPU prefixes. They include the case
where the CPU handles every site. The standalone benchmark rejects this
last case so that a reported GPU run must actually commit sites on CUDA.

| Input | Hull Tet4 | Final Tet4 | Exterior triangles | Min MMG | p01 | Median | Max. relative volume change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 64 | 16,306,624 | 12,153,248 | 1,485,536 | 0.3849 | 0.5480 | 0.7632 | 2.1e-13 |
| Gyroid × 64 | 3,940,068 | 2,229,708 | 748,192 | 0.2550 | 0.5110 | 0.7372 | 4.5e-14 |

We reused the [frozen inputs](../2026-12-19-hull/) and checked the digests
of the coordinates, initial cells, oriented skin, cap tags, periodic pairs,
insertion order and point-location hints. Each mesh repeats one native
cell four times on each axis. We verified that the GPU commits and
deferred sites account for the entire suffix. Each run checked positive
orientation, coverage, face incidence and local Delaunay predicates on
the conditioned 2⁻⁴⁰ grid. The solid audit checks all nodes, orientation,
conformity and the complete oriented exterior on physical coordinates.
We rechecked cap labels and opposite periodic triangles for both inputs.
We required relative volume change at most 1e-9, no reduction in minimum
quality beyond 1e-12 and no MMG score below 0.2. These are fixed-node
meshing measurements. We did not repeat the analytic wall-distance study
or solve an FEA problem.

## Replay

Follow the [build and input instructions](../README.md#replay) for each
revision. Keep the matching DLL beside each executable. In a repository
root with the current release build, use the commands below to compare
schedules. To reproduce the historical control use the first command
with the executable from `3bcda5c3`. Save the output of each invocation
before the next one.

```powershell
$app = "target/release/resident.exe"
$case = "target/resident-commit/schwarz_native-4"
& $app $case cuda-regions 4 65536 audit
& $app $case cuda-regions 4 65536 audit --bootstrap 16384
& $app $case cuda-regions 4 65536 audit --retry-percent 75
& $app $case cuda-regions 4 65536 audit --bootstrap 16384 --retry-percent 75
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none --export=sqlite -o target/wave-study $app $case cuda-regions 4 65536 skip --bootstrap 16384 --retry-percent 75
```

For gyroid use `gyroid_adaptive-4` and limit the wave to 35,393 sites.
Both inputs use shuffle seed 3179, double precision and one numerical
thread outside explicit worker pools. The driver requests four CPU
workers. Repairs use a four-thread Rayon pool above 32 deferred sites
and one thread otherwise. Every Schwarz P trial used four workers for
repairs and every gyroid trial used one.

We ran this study on 19 December 2026 on a Core Ultra 9 285K with 24
logical CPUs, 68,062,457,856 bytes of RAM, Windows 11 Pro x86-64 build
26200 and an RTX 5090 with 32 GB and driver 621.40. Rust 1.99.1 release
with thin LTO, MSVC 14.44, CUDA 13.5.37 targeting sm_120 with fused
multiply-add disabled and Nsight Systems 2026.5.2.
