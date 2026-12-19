# Profiling the resident Delaunay pass

The updated CUDA pass cut the median time from 12.51 s to 6.79 s on
Schwarz P × 27 and from 6.13 s to 3.22 s on the held-out gyroid.
Both results beat the updated 16-worker CPU control in all three rounds.

CPU region selection accounted for most of the savings. On Schwarz P,
remapping and selection dropped by 4.51 s. Hull fill dropped by 1.19 s,
including a 1.04 s reduction in the GPU event timer. The smaller face
records and parallel sort also reduced peak host memory by 573 MiB.
These changes affect the experimental benchmark and shared example.
The library defaults are unchanged.

## Timed release runs

| Input | Method | GPU events (s) | Hull (s) | Remap + select (s) | Pass (s) | Pass range (s) | Peak host (MiB) |
| --- | --- | ---: | ---: | ---: | ---: | --- | ---: |
| Schwarz P × 27 | Original CUDA | 2.022 | 3.537 | 8.986 | 12.514 | 12.489 to 12.782 | 2841 |
| Schwarz P × 27 | Updated CUDA | 0.983 | 2.343 | 4.477 | 6.789 | 6.760 to 6.944 | 2268 |
| Schwarz P × 27 | Updated CPU, 16 workers | — | 5.379 | 3.295 | 8.809 | 8.614 to 8.915 | 2150 |
| Gyroid × 64 | Original CUDA | 1.290 | 2.046 | 4.112 | 6.133 | 6.107 to 6.436 | 1540 |
| Gyroid × 64 | Updated CUDA | 0.794 | 1.611 | 1.608 | 3.219 | 3.142 to 3.356 | 1308 |
| Gyroid × 64 | Updated CPU, 16 workers | — | 2.868 | 1.481 | 4.349 | 4.231 to 4.451 | 1189 |

Stage medians are independent. GPU events cover the wave kernels and
associated synchronization inside the hull timer. The memory column is
the largest process working-set peak sampled every 25 ms. The raw records
retain the original native input metadata from the frozen study.

Each time is a median of three fresh processes. The range covers the
fastest and slowest pass. In round one the order was CPU, original CUDA,
updated CUDA. We moved the first method to the end after each round. The
original CUDA executable and DLL come from `08bfc763`. Both CUDA runs
have four CPU workers available. The CPU control has 16 and uses the new
selector. File I/O, common point-location hints, native mesh preparation
and audits fall outside the timer. The pass includes initialization, hull
fill, node remapping and region selection. No profiler ran during timing.

The [Schwarz P](schwarz_native-3.json) and [gyroid](gyroid_adaptive-4.json)
records include timings, peak process working set, explicit device buffers,
retries, input digests and quality metrics. Each specimen repeats a single
periodic cell at fixed resolution. These measurements cover an optional
remeshing pass. They do not measure solver accuracy or time to solution.

After each run the Rust verifier checked local Delaunay predicates on
the conditioned hull and audited all solid cells on physical coordinates.
All 18 runs passed. Each input produced one set of Tet4 cells across all
methods. Cell order varied. To compare sets, sort each tetrahedron's four
node IDs, encode each row as four little-endian 32-bit integers, sort the
16-byte rows lexicographically and compare SHA-256 digests. The 16-worker
control also matched the original serial output in order.

Schwarz P retained 5,127,156 cells and 658,044 oriented exterior faces.
Gyroid retained 2,229,708 cells and 748,192 faces. The maximum relative
volume difference from the native meshes was 1.61 × 10⁻¹³. Minimum MMG
quality was unchanged. Coordinates, tags and periodic pairs were fixed
inputs verified by digest.

One extra Schwarz P process finished writing the output before the timing
script obtained its exit status. Its connectivity digest matched, but the
timing was unavailable. We kept the four completed runs, waited explicitly
for process exit on subsequent trials and repeated that missing trial.

## Nsight Systems

The [trace summary](traces.json) totals GPU execution times across all waves
on Schwarz P × 27. Each row is a separate profile. These are diagnostics,
so use the interleaved results above for speed comparisons.

| Cumulative experiment | Discovery and claims (ms) | Conflict resolution and staging (ms) |
| --- | ---: | ---: |
| Original | 1,014 | 934 |
| One warp per block | 731 | 994 |
| Group slot reservations within a warp | 743 | 260 |
| Build each cavity in private scratch | 694 | 262 |

The original run spent 99.7% of kernel time in these two kernels.
Publishing staged tetrahedra took 5 ms, and copies in both directions
took 61 ms. The longest staging launch lasted 23.8 ms. When each group of
active lanes reserved slots together it fell to 1.3 ms. An inclusive scan
gives each lane a disjoint interval. If the combined request exceeds the
remaining capacity, each lane tries its original bounded reservation.

In the final build the two kernels took 694 and 263 ms. Across all
kernels, execution fell from 1.954 to 0.962 s. The new NVTX ranges
measured 2.221 s in resident fill after CUDA initialization, 0.076 s
restoring node IDs and 3.477 s selecting regions. The four-worker face
sort accounted for 0.873 s of selection. The remaining 2.604 s includes
building face records, grouping and joining adjacent regions, evaluating
quality and collecting the output. Profile those steps separately before
changing the selector again.

Each incident face now occupies 16 bytes instead of 40 on this platform.
It stores three 32-bit vertex IDs and a 31-bit cell ID with one orientation
bit. The study drivers check the index bounds. The single-worker route
sorts serially. Parallel routes sort in a Rayon pool with the requested
worker count. The region matching and quality rules are unchanged.

## Nsight Compute

We captured the 281st launch of each hot kernel. Discovery and staging
used 165 blocks of 128 threads originally and 652 blocks of 32 after the
change. Achieved occupancy fell slightly, from 7.73% to 7.40% in discovery
and from 8.17% to 7.06% in staging. The staging issue slots were busy
3.57% of the time compared with 0.52% originally. The single most useful
change in the traces was grouping allocation requests.

Nsight Compute replayed each kernel 21 times. Clocks and caches were left
uncontrolled. The same wave number can have different active counts because
GPU insertion order varies. The reported L2 hit rate exceeded 100% in the
original discovery kernel. We excluded it. Compare kernel times with Systems.

## Replay

Use the [benchmark build and inputs](../README.md#replay) with the two
Nsight CLIs on PATH. The machine was a Core Ultra 9 285K with 24 logical
CPUs and 68,062,457,856 bytes of RAM, Windows 11 Pro x86-64 build 26200,
and an RTX 5090 with driver 621.40. We used Rust 1.99.1 release with thin
LTO, MSVC 14.44, CUDA 13.5.37, double precision, Nsight Systems 2026.5.2
and Nsight Compute 2026.4.1 on 19 December 2026.

```powershell
$app = "target/release/resident.exe"
$case = "target/resident-commit/schwarz_native-3"
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none --export=sqlite -o target/timeline $app $case cuda 4 65536 skip
ncu --clock-control none --cache-control none --set detailed --kernel-name "regex:claim_resident|resolve_and_stage" --launch-skip 560 --launch-count 2 -o target/wave281 $app $case cuda 4 65536 skip
& $app $case cuda 4 65536 audit
& $app $case cpu 16 2048 audit
```

For gyroid use `gyroid_adaptive-4`, CUDA wave limit 35,393 and CPU hint
width 1,106. Keep each release executable beside its own CUDA DLL. For the
original build use the instructions at `08bfc763`. Reuse the same input
arrays and check their digests before comparison. The executable overwrites
the two output arrays on each invocation.
