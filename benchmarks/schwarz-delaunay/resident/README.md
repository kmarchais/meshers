# Resident CUDA cavity search on periodic microstructures

## Measurements on 19 December 2026

Four CPU workers finished first in all twelve timed comparisons. On Schwarz P,
CUDA went from **3.03×** the four-worker time at 42,320 nodes to **1.25×**
at 1,075,150 nodes. It beat serial insertion at both larger sizes. Keep
the native generator as the default. Where a fixed-boundary Delaunay pass
is useful, use the CPU workers for now.

| Input | Nodes | Serial (s) | 4 workers (s) | CUDA + 4 workers (s) |
| --- | ---: | ---: | ---: | ---: |
| [Schwarz P × 1](2026-12-19/schwarz_native-1.json) | 42,320 | 0.544 (0.540–0.566) | 0.412 (0.410–0.435) | 1.248 (1.247–1.255) |
| [Gyroid × 8](2026-12-19/gyroid_adaptive-2.json) | 72,321 | 1.091 (1.068–1.137) | 0.764 (0.754–0.773) | 2.189 (2.171–2.206) |
| [Schwarz P × 8](2026-12-19/schwarz_native-2.json) | 323,513 | 7.892 (7.585–7.996) | 4.288 (4.255–4.339) | 6.590 (6.578–6.657) |
| [Schwarz P × 27](2026-12-19/schwarz_native-3.json) | 1,075,150 | 33.316 (32.697–34.575) | 18.113 (18.052–18.994) | 22.728 (22.693–22.968) |

Each cell gives the median and range of three release runs after one
validation run per method. The method order reverses on successive rounds.
Each trial starts a fresh process. The pass includes hull construction,
restoring the original node order and selecting improving regions. CUDA
initialization, transfers, retries and CPU commits count towards its time.
Process launch, file exchange, input preparation, shared hints and validation
are separate. The [previous study](../README.md) timed a different interval.

### Cost starting from a native mesh

| Input | Native only (s) | With serial pass (s) | With 4 workers (s) | With CUDA + 4 workers (s) |
| --- | ---: | ---: | ---: | ---: |
| Schwarz P × 1 | 5.66 | 6.25 | 6.11 | 6.95 |
| Gyroid × 8 | 1.76 | 2.94 | 2.61 | 4.03 |
| Schwarz P × 8 | 5.64 | 13.84 | 10.23 | 12.54 |
| Schwarz P × 27 | 5.91 | 40.55 | 25.35 | 29.97 |

These are estimates for the tiled workflow. Each Delaunay total adds the one-time
hint preparation and median pass to the single native measurement. They
exclude exchange with the benchmark executable. Generating every period
independently or meshing the full field at once would have different costs.

### Where the time went

| Input | Native (s) | Hints (s) | Hull (s) | CUDA kernels (s) | Host peak (MiB) | GPU buffers (MiB) |
| --- | ---: | ---: | --- | ---: | --- | ---: |
| Schwarz P × 1 | 5.658 | 0.045 | 0.369 / 0.243 / 1.077 | 0.587 | 100 / 101 / 225 | 20.7 |
| Gyroid × 8 | 1.763 | 0.082 | 0.765 / 0.444 / 1.867 | 1.083 | 168 / 169 / 294 | 33.7 |
| Schwarz P × 8 | 5.636 | 0.310 | 5.391 / 2.275 / 4.256 | 1.131 | 752 / 750 / 874 | 143.1 |
| Schwarz P × 27 | 5.913 | 1.324 | 25.243 / 9.712 / 14.573 | 1.587 | 2514 / 2509 / 2642 | 470.3 |

Native time covers generating one cell, joining its copies and writing the
input once. It is the common starting cost for all three variants. Hints
also run once. Hull and host memory columns follow the same serial,
four-worker, CUDA order as above. Hull times are medians. Host peaks are
the largest child working-set peaks observed at 25 ms intervals across
timed runs. GPU memory counts explicit allocations only. CUDA events cover
discovery, claims and conflict resolution, excluding snapshot updates.

On the largest input the two kernels took 1.59 s of a 22.73 s pass.
Subtracting their time from each run leaves a median of 21.19 s, still
above 18.11 s for four CPU workers.
The device handled up to 2,048 queries per batch, just 16 blocks of 128
threads. The host still rebuilt the new cells, published changes one by
one and sent 1.88 GB of changed slots back to the device over 524 batches.
The next experiment should profile those stages separately, then test
building and linking disjoint replacements on the GPU. Preserve ordered
CPU retries and the connectivity checks as controls.

| Input | Batch width | Device queries | Device plans used | CPU retries | Stale | Slot uploads (MB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 1 | 128 | 40,268 | 24,919 (61.9%) | 14,997 | 4,548 | 68.9 |
| Gyroid × 8 | 141 | 70,269 | 54,174 (77.1%) | 15,717 | 6,112 | 129.5 |
| Schwarz P × 8 | 631 | 321,461 | 242,616 (75.5%) | 77,256 | 32,140 | 561.5 |
| Schwarz P × 27 | 2048 | 1,073,098 | 856,961 (79.9%) | 212,506 | 109,380 | 1882.4 |

Each changed slot costs 36 bytes. A retry means the first proposal needed
CPU planning. A stale proposal needed another search after earlier commits,
so these two counts overlap. On the largest input 118,915 queries reached
the infinite hull, 93 exceeded the cavity buffer and 93,498 lost ownership
conflicts. Another 3,631 device proposals became stale before publication.

### Returned mesh

| Input | Native → final Tet4 | Minimum | First percentile | Median | Relative volume change |
| --- | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 1 | 189,873 → 189,896 | 0.3849 | 0.5393 → 0.5470 | 0.7524 → 0.7625 | 4.2e-15 |
| Gyroid × 8 | 278,904 → 278,706 | 0.2550 | 0.5030 → 0.5107 | 0.7302 → 0.7371 | 8.4e-15 |
| Schwarz P × 8 | 1,518,984 → 1,519,160 | 0.3849 | 0.5393 → 0.5476 | 0.7524 → 0.7630 | 2.9e-14 |
| Schwarz P × 27 | 5,126,571 → 5,127,156 | 0.3849 | 0.5393 → 0.5479 | 0.7524 → 0.7631 | 1.6e-13 |

The ordered hull and final connectivity matched across all methods on all
48 runs within their respective cases. The MMG quality minimum stayed
constant and no returned tetrahedron scored below 0.2. The 27-cell case
replaced 338,598 tetrahedra with 339,183 and preserved all 658,044 oriented
exterior triangles.

The six cap labels matched their coordinate planes. Translating each
negative cap through the periodic node map reproduced the positive cap
with reversed orientation, including all 62,667 face pairs on the largest
mesh. These checks ran on the saved input arrays after timing. The output
uses the same arrays and the audit checks the full oriented surface.
The [raw records](2026-12-19/) include input digests, node-pair counts,
volumes and the full timing samples.

### Configuration

The controls use the local Delaunay algorithm from `cee37331` with the
shared patch construction refactor in this experiment. A separate
[CPU profile](../README.md) motivated the search work. All trials ran on
Windows 11 x86-64 build 26200, Intel Core Ultra 9 285K (24 logical CPUs,
68,062,457,856 bytes RAM), GeForce RTX 5090 (32 GB), driver 621.40.
Rust 1.99.1 release with thin LTO, MSVC 14.44, CUDA 13.5.37 targeting
sm_120 with fused multiply-add disabled, Python 3.12 and Meshers 0.4.1.
The local wheel's SHA-256 was
`d0c5dd64d2838518780e8fdd97d73a597ba42b8c869530a756bba9fc12ed0722`.
Only this configuration was measured.

## What runs on the GPU

The [CUDA engine](cavities.cu) keeps the sites, tetrahedra, four reciprocal
links per cell and a per-cell ownership stamp in device memory. The CPU
bootstraps 2,048 insertions after the first tetrahedron. Each subsequent
batch sends the slots changed by the preceding commits and the site and
starting slot for each new query. A CUDA thread walks to a conflict,
grows the connected cavity and records which faces separate it from the
surviving mesh. Proposals compete for each removed cell by atomic maximum
with earlier input indices taking precedence. A second kernel checks both
the removed cells and the neighbours across the cavity boundary.

The [Rust adapter](../../../crates/meshers-core/src/delaunay/parallel/resident.rs)
turns those face masks into replacement tetrahedra, checks orientation,
stitches the links and publishes in input order. It repeats stale searches
against the current hull. The CUDA rejection counts in each record give, in
order, stalled walks, contact with the infinite hull, uncertain in-sphere
signs, overflow beyond 64 cells, and conflicts with earlier proposals.
Those sites take the CPU path. The earlier [point-location experiment](../README.md)
offloaded only the choice of starting vertex.

Predicate inputs use the same binary grid as the first Schwarz P study.
Coordinate differences are exact in double precision for these inputs.
The device rejects determinants within 1e-12 times the fifth power of the
largest translated coordinate magnitude. The CPU uses adaptive predicates
on retries. Physical coordinates stay unchanged. This filter and the packed
indices are specific to this experiment. The opt-in engine is a trusted
numerical adapter. The ordinary library build has no CUDA dependency.

## Input and verification

The [driver](../../../demos/solver/schwarz_scaling.py) builds one native
cell with the [existing generator](../../../demos/solver/release_wheel_comparison.py)
and repeats it in each direction. It identifies nodes using periodic pair IDs
and integer translations. It removes internal caps and retains the original
tags on the exterior. Each tiled domain is one connected mesh for insertion,
including the seams. Increasing the number of periods keeps local resolution
constant. These are repeated motifs, so the results tell us little about
graded or random fields.

All methods use the same shuffled node order (NumPy default generator, seed
3179) and the same CPU k-d tree hints computed from growing prefixes.
The serial and parallel controls use the existing local Delaunay algorithm.
The GPU batch size is the number of nodes divided by 512, rounded down and
clamped to 128–2,048. The CPU pool uses four workers for both parallel paths.
After filling the hull, all use the same [region selection](../../../crates/meshers-core/examples/schwarz_delaunay/regions.rs).

Reject an output if ordered hull or retained Tet4 connectivity differs from
the serial control. Check every node is used, all determinants are positive,
each interior face appears twice with opposite orientations and the oriented
exterior equals the expected skin. Require both outer periodic node maps
and translated coordinates to agree within 1e-12, no decrease in minimum
MMG quality beyond 1e-12 and relative volume change at most 1e-9. Audit each
method during warm-up, then compare SHA-256 digests of both arrays on every
timed run. This test measures fixed-node meshing. It includes no stiffness
solve or new measurement of distance to the analytic wall.

## Replay

Run from the repository root in an x64 Visual Studio developer shell with a
local Meshers release wheel. Use one numerical thread for the native cell.
The four-worker Rust and SciPy pools request their counts explicitly.
The example targets the RTX 5090 on Windows.

```powershell
$src = "benchmarks/schwarz-delaunay/resident"
New-Item -ItemType Directory -Force target/release
$env:CAVITY_LIB_DIR = (Resolve-Path target/release).Path
Push-Location target/release -ErrorAction Stop
try {
    nvcc -std=c++20 -O3 --fmad=false -arch=sm_120 --shared "../../$src/cavities.cu" -o cavities.dll
    if ($LASTEXITCODE) { throw "CUDA cavity build failed" }
} finally {
    Pop-Location
}
cargo build --locked --release --manifest-path "$src/Cargo.toml" --target-dir target
if ($LASTEXITCODE) { throw "Resident benchmark build failed" }
$wheels = @(Get-ChildItem target/wheels/meshers-*.whl)
if ($wheels.Count -ne 1) { throw "Select one release wheel from this checkout" }
$wheel = $wheels[0].FullName
$env:OPENBLAS_NUM_THREADS = $env:MKL_NUM_THREADS = $env:OMP_NUM_THREADS = $env:RAYON_NUM_THREADS = "1"
foreach ($case in "schwarz_native", "gyroid_adaptive") {
    $sizes = if ($case -eq "schwarz_native") { 1,2,3 } else { 2 }
    foreach ($n in $sizes) {
        uv run --no-project --python 3.12 --with $wheel --with fedoo==1.0.0b2 --with pyvista --with psutil python demos/solver/schwarz_scaling.py "target/resident/$case-$n" $case $n
        if ($LASTEXITCODE) { throw "Resident study failed for $case at size $n" }
    }
}
```
