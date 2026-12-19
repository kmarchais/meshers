# Point location during CPU repairs

In the [wave study](../2026-12-19-waves/README.md), a single search for a
deferred point could dominate CPU repairs on Schwarz P × 64. We saved
four GPU outputs before CPU insertion. The old code scanned 7,866,817
cell slots across four searches. The new code finished all 888 walks,
including 25 replans, without a scan. The longest visited 34 cells.

## Why the walks started far away

The benchmark uses a k-d tree to find a nearby vertex in an earlier
prefix of the shuffled points. CUDA sometimes defers both points to
the CPU. Four workers plan 16 insertions on one snapshot, so even a
neighbour earlier in that batch is still missing.

On snapshot 1, for example, site 617036 pointed to site 469137. They
were sixth and third in the deferred list. The old walk started at
the last finite cell in the reconstructed hull. After 256 steps it
switched to a linear search that examined 324,560 slots. Continuing
the walk in a diagnostic build found a conflict 71 steps later.

The [new lookup](../../../../crates/meshers-core/src/delaunay/parallel.rs)
tries the missing neighbour's own hint once. That led to vertex 246482
in this example. Each candidate must name a live finite cell containing
the vertex. Two lookups bound the work even for cyclic hints. If neither
works, the previous start, 256-step walk and exhaustive search remain
available. No new spatial index, tolerance or CUDA kernel is needed.

## Replaying identical hulls

We compared `d22efb39` and `50ebfe74` on the same cell tables and
deferred lists. The [records](replay.json) include snapshot fingerprints,
the old scans, the new walk counts and all 24 timing samples. We kept a
control with no scan and three cases with scans. This selection measures
the cost of a failed walk. It cannot estimate how often one occurs.

| Snapshot | Bootstrap | Retry target | Deferred | Scans before → after | Before (ms) | After (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 16,384 | 75% | 136 | 0 → 0 | 2.84 (2.75 to 2.88) | 2.98 (2.68 to 3.20) |
| 1 | 2,048 | Off | 225 | 1 → 0 | 40.21 (39.53 to 41.00) | 4.47 (3.37 to 4.54) |
| 2 | 16,384 | Off | 194 | 2 → 0 | 857.39 (695.59 to 1463.49) | 3.45 (3.04 to 3.52) |
| 3 | 16,384 | 75% | 308 | 1 → 0 | 62.12 (60.33 to 63.47) | 4.09 (3.99 to 4.62) |

Times cover the entire CPU repair stage, including thread pool creation,
planning, retries and commits. Two scans on the same hull can overlap.
Each entry shows the median and range in milliseconds for three fresh
release processes. We alternated which build ran first by snapshot and
round. We collected scan and step counts separately. Snapshot I/O and GPU
region selection fall outside the repair timer. In every timed replay,
the SHA-256 digests of the ordered hull and selected tetrahedra matched
the capture. The control median increased by 0.13 ms. Its ranges overlap,
so three runs are too few to resolve that difference.

## Live CUDA runs

The interleaved full-pass comparison is queued for Schwarz P × 64
and the held-out gyroid × 64. Both runs use a 16,384-site bootstrap
and a 75% retry target. The replay results above describe CPU repairs
only. Live pass times and independent mesh audits are pending.

The captured input has 2,528,801 sites. We used the
[frozen Schwarz P input](../2026-12-19-hull/README.md), tiled four times
per axis, with shuffle seed 3179 and double precision. The hull uses
a 2⁻⁴⁰ grid. The GPU selector operates on the original coordinates.
The driver requests four workers and limits numerical libraries to one
thread. We kept the CUDA schedule defaults unchanged.

We ran on 19 December 2026 with a Core Ultra 9 285K, 24 logical CPUs,
68,062,457,856 bytes of RAM, Windows 11 Pro x86-64 build 26200 and an
RTX 5090 with 32 GB and driver 621.40. Both builds used Rust 1.99.1
release with thin LTO, MSVC 14.44 and the same CUDA 13.5.37 library
built for sm_120 with fused multiply-add disabled.

## Reproduction

The [regression test](../../../../crates/meshers-core/src/delaunay/parallel.rs)
builds a 260-slab prism without CUDA. It verifies that the old start
exhausts the walk, the second hint finds a conflict and cyclic hints
produce the same replacement by scanning.

```powershell
cargo test --locked -p meshers-core --features experimental-cavities --lib pending_neighbour_still_gives_a_local_walk
```

For live runs, follow the [build and input instructions](../README.md#replay)
at each revision. Use the same library and one numerical thread outside
explicit worker pools. Save each run's output before the next invocation.

```powershell
$app = "target/release/resident.exe"
$case = "target/resident-commit/schwarz_native-4"
& $app $case cuda-regions 4 65536 audit --bootstrap 16384 --retry-percent 75
& $app target/resident-commit/gyroid_adaptive-4 cuda-regions 4 35393 audit --bootstrap 16384 --retry-percent 75
```

For a paired replay, apply the [capture patch](replay.patch) in scratch
copies of both revisions before building. Use only a trusted snapshot
from the same input, order and bootstrap. It stores two little-endian
u32 counts (slots and deferred sites), deferred IDs, then eight u32
values per cell slot. The roughly 530 MB files stay local. Independent
CUDA runs can assign different slots. The example below captures a
fresh hull with the old build and reuses it with both patched executables.
Set `$before` and `$after` to their paths. Check the SHA-256 digests of
both output files after capture and after each replay.

```powershell
$case = "target/resident-commit/schwarz_native-4"
$settings = @($case, "cuda-regions", 4, 65536, "skip", "--bootstrap", 16384, "--retry-percent", 75)
$env:SAVE_WAVES = "target/snapshot.bin"
& $before @settings
Get-FileHash "$case/hull.bin", "$case/out.bin"
Remove-Item Env:SAVE_WAVES
$env:REPLAY_WAVES = "target/snapshot.bin"
foreach ($exe in $before, $after) {
    $run = & $exe @settings | ConvertFrom-Json
    $run.gpu.report.fallback_seconds
    Get-FileHash "$case/hull.bin", "$case/out.bin"
}
Remove-Item Env:REPLAY_WAVES
```

Use the bootstrap and retry settings in the records to exercise the other
schedules. During replay the patch bypasses the wave kernels, so only
the CPU repair timer is meaningful for this comparison.
