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

## Fresh CUDA fills on the RTX 3070 Ti Laptop GPU

The full pass and repair columns show medians and ranges. Each build
ran three times on each input. We used Schwarz P to identify the slow
searches and kept gyroid as a separate check.

| Input | Build | Median hull (s) | Pass (s) | CPU repairs (ms) | Peak host (MiB) |
| --- | --- | ---: | ---: | ---: | ---: |
| [Schwarz P × 64](schwarz_native-4.json) | Before | 7.649 | 8.927 (8.862 to 9.435) | 75.49 (5.14 to 616.98) | 5,054 |
| [Schwarz P × 64](schwarz_native-4.json) | After | 7.535 | 8.774 (8.585 to 8.789) | 6.62 (4.95 to 7.97) | 5,053 |
| [Gyroid × 64](gyroid_adaptive-4.json) | Before | 2.780 | 3.013 (3.002 to 3.040) | 0.09 (0.00 to 0.17) | 1,261 |
| [Gyroid × 64](gyroid_adaptive-4.json) | After | 2.798 | 3.084 (2.426 to 3.139) | 0.46 (0.15 to 0.46) | 1,261 |

On Schwarz P, the median repair time fell from 75.49 ms to 6.62 ms.
The old build spent 5.14, 75.49 and 616.98 ms in repairs. All three
updated runs finished repairs in under 8 ms. The median full pass fell
by 154 ms (1.7%). The GPU deferred 167 to 366 sites per fill. Other
stages varied too, including a 134 ms difference in median region
selection time. The paired replays above isolate the lookup change.
Three fresh fills cannot establish a typical tail latency or attribute
the whole pass difference to that change.

On gyroid, the updated median was 71 ms slower (2.3%). The pass ranges
overlap. CUDA deferred at most 15 sites, and repairs took less than
0.5 ms in every run. The fastest updated pass includes just 170 ms of
CUDA initialization, compared with 723 to 755 ms in the other five
runs. We kept it. There is no evidence here of a speedup on gyroid.

We interleaved the release builds, reversing the order each round.
We started with the original on Schwarz P and the update on gyroid.
Each run generated a fresh GPU hull. We set the CPU bootstrap to 16,384
sites after the four seed vertices, the retry target to 75% and the
worker count to four. The defaults remain 2,048 and no feedback.
The hull timer includes initialization, validation, bootstrap, CUDA,
reconstruction, repairs and assembly.
The pass also restores node IDs and selects regions. File I/O, hint
generation and audits are outside both timers. The last column reports
the highest process working set across three runs, including audits.

## Checks and scope

| Input | Nodes | Hull Tet4 | Final Tet4 | Exterior faces | Min MMG | p01 | Median | Max. relative volume change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 64 | 2,528,801 | 16,306,624 | 12,153,248 | 1,485,536 | 0.3849 | 0.5480 | 0.7632 | 2.12e-13 |
| Gyroid × 64 | 566,289 | 3,940,068 | 2,229,708 | 748,192 | 0.2550 | 0.5110 | 0.7372 | 4.46e-14 |

Every timed run used the GPU selector. An untimed CPU selection on the
same hull matched the ordered tetrahedra and the count of removed cells.
Different GPU fills can change cell order. Sorting the four node IDs
within each tetrahedron and then sorting the rows gave the same SHA-256
digest as the [earlier reference](../2026-12-19-regions/README.md)
for each input. GPU commits, deferred points, the bootstrap and four
seed vertices accounted for every site.

On a separate 42,320-node Schwarz P cell we also checked the updated
build with the default schedule and the study schedule. Both produced
189,896 tetrahedra and passed the hull and solid checks.

We compared [fixed inputs](../2026-12-19-hull/README.md) with shuffle
seed 3179, four repeats along each axis and double precision. The hull
audit checks site coverage, positive orientation, face incidence and
local Delaunay predicates on the 2⁻⁴⁰ grid. The solid audit uses physical
coordinates and checks every node, cell orientation, face incidence and
the entire oriented exterior. We checked cap labels and opposite periodic
triangles against the frozen pairs. We required relative volume change
at most 1e-9, minimum MMG quality within 1e-12 of the native minimum or
higher, and no score below 0.2. These fixed-node runs do not measure
analytic surface error or FEA accuracy.

## Machines and builds

Both measurements ran on 19 December 2026. Compare builds within each
experiment. The live fills used a different machine from the fixed-hull
replays. In particular, the GPU wave controller caps feedback at 64
sites per streaming multiprocessor.

| Measurement | CPU | Logical CPUs | RAM (bytes) | Windows 11 Pro x86-64 build | GPU | SMs | Driver | CUDA |
| --- | --- | ---: | ---: | ---: | --- | ---: | --- | --- |
| Fixed-hull replay | Core Ultra 9 285K | 24 | 68,062,457,856 | 26200 | RTX 5090, 32 GB | 170 | 621.40 | 13.5.37, sm_120 |
| Live fills | Core i7-12700H | 20 | 34,070,847,488 | 26300 | RTX 3070 Ti Laptop, 8 GB | 46 | 591.44 | 13.4.59, sm_86 |

We used Rust 1.99.1 release with thin LTO and MSVC 14.44. The two
revisions on each machine shared a CUDA library built with fused
multiply-add disabled. The laptop ran on mains power with Ultimate
Performance active. We verified the power source and plan before and
after each timed process.

## Reproduction

The [regression test](../../../../crates/meshers-core/src/delaunay/parallel.rs)
builds a 260-slab prism without CUDA. It verifies that the old start
exhausts the walk, the second hint finds a conflict and cyclic hints
produce the same replacement by scanning.

```powershell
cargo test --locked -p meshers-core --features experimental-cavities --lib pending_neighbour_still_gives_a_local_walk
```

For live runs, follow the [build and input instructions](../README.md#replay)
at each revision. Set `-arch=sm_86` for the laptop. Both builds should
use the same CUDA library and one numerical thread outside
explicit worker pools. Save each run's output before the next invocation.

```powershell
$app = "target/release/resident.exe"
$case = "target/resident-commit/schwarz_native-4"
& $app $case cuda-regions 4 65536 audit --bootstrap 16384 --retry-percent 75
if ($LASTEXITCODE) { throw "Schwarz P audit failed" }
& $app target/resident-commit/gyroid_adaptive-4 cuda-regions 4 35393 audit --bootstrap 16384 --retry-percent 75
if ($LASTEXITCODE) { throw "Gyroid audit failed" }
```

For a paired replay, apply the [capture patch](replay.patch) in scratch
copies of both revisions before building. Use only a trusted snapshot
from the same input, order and bootstrap. It stores two little-endian
u32 counts (slots and deferred sites), deferred IDs, then eight u32
values per cell slot. The roughly 530 MB files stay local. Independent
CUDA runs can assign different slots. The example below captures a
fresh hull with the old build and reuses it with both patched executables.
Set `$before` and `$after` to their paths. The script compares both
SHA-256 digests with the capture before reporting each replay time.

```powershell
$case = "target/resident-commit/schwarz_native-4"
$settings = @($case, "cuda-regions", 4, 65536, "skip", "--bootstrap", 16384, "--retry-percent", 75)
$outputs = "$case/hull.bin", "$case/out.bin"
$saved, $replayed = $env:SAVE_WAVES, $env:REPLAY_WAVES
try {
    $env:REPLAY_WAVES = $null
    $env:SAVE_WAVES = "target/snapshot-$([guid]::NewGuid()).bin"
    & $before @settings
    if ($LASTEXITCODE -or !(Test-Path -LiteralPath $env:SAVE_WAVES -PathType Leaf)) {
        throw "Hull capture failed"
    }
    $expected = (Get-FileHash -LiteralPath $outputs -ErrorAction Stop).Hash
    $env:REPLAY_WAVES = $env:SAVE_WAVES
    $env:SAVE_WAVES = $null
    foreach ($exe in $before, $after) {
        $json = & $exe @settings
        if ($LASTEXITCODE) { throw "Hull replay failed for $exe" }
        $actual = (Get-FileHash -LiteralPath $outputs -ErrorAction Stop).Hash
        if (($actual -join ',') -ne ($expected -join ',')) { throw "Replay changed connectivity" }
        ($json | ConvertFrom-Json -ErrorAction Stop).gpu.report.fallback_seconds
    }
} finally {
    $env:SAVE_WAVES, $env:REPLAY_WAVES = $saved, $replayed
}
```

Use the bootstrap and retry settings in the records to exercise the other
schedules. During replay the patch bypasses the wave kernels, so only
the CPU repair timer is meaningful for this comparison.
