# Resident CUDA Bowyer-Watson on periodic microstructures

The [GPU scheduling study](2026-12-19-graph/README.md) runs the full
adaptive wave loop in a conditional CUDA graph. Pass `--scheduler gpu`
after `audit` or `skip` with `cuda` or `cuda-regions`. The default is
`--scheduler host`. Rebuild both the executable and CUDA library.

The [CubeCL comparison](../conflicts/README.md) replays integer conflict
detection on seven waves from Schwarz P and gyroid. It measures the cost
of waiting for each wave separately from batched throughput.

The [point location study](2026-12-19-location/README.md) replays CPU
repairs on four saved Schwarz P hulls. When a nearby vertex is still
waiting for insertion, following its own hint avoided all four linear
scans in the captures.

The [wave scheduling experiment](2026-12-19-waves/README.md) compares a
larger CPU bootstrap and retry feedback, separately and together. The
standalone executable accepts `--bootstrap` and `--retry-percent` after
`audit` or `skip` for `cuda` and `cuda-regions`. Omitting both keeps the
original 2,048 CPU insertions and cell-count schedule.

The [hull construction profile](2026-12-19-hull/README.md) separates
CUDA waves from CPU validation, reconstruction, repairs and final assembly.
It compares two host changes using the same CUDA binary throughout.

Use `cuda-regions` to run face matching, connected components, quality
comparison and stable output compaction on the GPU. The [region selection
study](2026-12-19-regions/README.md) compares it with `cuda`, which uses
the same GPU hull algorithm and selects regions on the CPU.

The [Nsight study](2026-12-19-nsight/README.md) profiles the GPU commit
engine at `08bfc763` and compares it with the version at `a1f70a61`.
The older timings below used a serial face sort. The current CPU selector
sorts with the same worker budget as the fill.

The [revision map](revisions.md) identifies the source for each experiment.

## GPU-resident replacement, stitching and commit (19 December 2026)

Moving replacement tetrahedron construction, internal adjacency stitching
(via edge-fan walks on the read-only snapshot), slot allocation and
conflict-free wave commits onto the GPU made CUDA faster than **both 4 and 16
CPU workers** starting around **500K nodes**.

On **Schwarz P × 27** (1,075,150 nodes, 5.13M tets), Delaunay hull fill
dropped from **14.57 s** (discovery-only CUDA) to **3.53 s** — **6.63× faster
than serial**, **2.75× faster than 4 CPU workers** and **1.51× faster than 16
CPU workers**. On **Schwarz P × 64** (2,528,801 nodes, 12.15M tets, 16.31M
hull tets), hull fill dropped to **9.07 s** vs **60.92 s** (serial), **24.94 s**
(4 workers) and **13.39 s** (16 workers).

### Delaunay hull fill (seconds, median and range of 3 timed runs)

| Input | Nodes | Native Tet4 | Serial (1w) | CPU (4w) | CPU (16w) | CUDA resident | vs 4w / 16w |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| [Schwarz P × 1](2026-12-19-commit/schwarz_native-1.json) | 42,320 | 189,873 | 0.320 (0.316–0.369) | 0.240 (0.228–0.245) | **0.171** (0.167–0.176) | 0.646 (0.642–0.660) | 0.37× / 0.26× |
| [Gyroid × 8](2026-12-19-commit/gyroid_adaptive-2.json) | 72,321 | 278,904 | 0.633 (0.626–0.655) | 0.424 (0.418–0.428) | **0.285** (0.277–0.290) | 0.845 (0.840–0.862) | 0.50× / 0.34× |
| [Schwarz P × 8](2026-12-19-commit/schwarz_native-2.json) | 323,513 | 1,518,984 | 4.376 (4.256–4.682) | 2.164 (2.143–2.207) | **1.319** (1.294–1.358) | 1.422 (1.418–1.432) | **1.52×** / 0.93× |
| [Gyroid × 64](2026-12-19-commit/gyroid_adaptive-4.json) | 566,289 | 2,231,232 | 10.649 (10.519–11.005) | 4.511 (4.468–4.678) | 2.474 (2.445–2.516) | **1.998** (1.997–2.045) | **2.26× / 1.24×** |
| [Schwarz P × 27](2026-12-19-commit/schwarz_native-3.json) | 1,075,150 | 5,126,571 | 23.442 (22.805–24.923) | 9.723 (9.645–9.765) | 5.350 (5.252–5.513) | **3.534** (3.448–3.537) | **2.75× / 1.51×** |
| [Schwarz P × 64](2026-12-19-commit/schwarz_native-4.json) | 2,528,801 | 12,151,872 | 60.920 (60.675–64.288) | 24.939 (24.718–26.697) | 13.387 (13.361–13.997) | **9.071** (9.029–9.099) | **2.75× / 1.48×** |

### Full pass including single-threaded `regions::select` (seconds)

| Input | Serial (1w) | CPU (4w) | CPU (16w) | CUDA resident |
| --- | ---: | ---: | ---: | ---: |
| Schwarz P × 1 | 0.485 (0.473–0.540) | 0.409 (0.387–0.416) | **0.340** (0.339–0.341) | 0.828 (0.818–0.831) |
| Gyroid × 8 | 0.943 (0.923–0.967) | 0.727 (0.714–0.744) | **0.596** (0.579–0.605) | 1.158 (1.149–1.175) |
| Schwarz P × 8 | 6.568 (6.507–7.034) | 4.193 (4.065–4.195) | **2.950** (2.937–3.017) | 3.161 (3.073–3.175) |
| Gyroid × 64 | 14.729 (14.433–15.193) | 8.516 (8.451–8.841) | 6.597 (6.458–6.607) | **5.936** (5.931–6.088) |
| Schwarz P × 27 | 31.732 (31.322–33.699) | 18.067 (17.818–18.121) | 14.108 (14.078–14.411) | **12.837** (12.642–13.138) |
| Schwarz P × 64 | 82.782 (81.965–85.927) | 46.349 (45.771–48.826) | 34.858 (34.740–35.371) | **33.224** (32.889–33.388) |

### Stage breakdown and GPU commit coverage

| Input | Waves | GPU committed | CPU fallback | Kernels (s) | Transfers (s) | Reconstruct (s) | Fallback (s) | VRAM (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 1 | 145 | 40,268 (100.00%) | 0 | 0.502 | 0.002 | 0.005 | 0.000 | 27.9 |
| Gyroid × 8 | 177 | 70,269 (100.00%) | 0 | 0.672 | 0.004 | 0.011 | 0.000 | 42.5 |
| Schwarz P × 8 | 254 | 321,461 (100.00%) | 0 | 1.054 | 0.017 | 0.045 | 0.000 | 190.2 |
| Gyroid × 64 | 283 | 564,235 (99.9996%) | 2 | 1.296 | 0.035 | 0.094 | 0.000 | 332.9 |
| Schwarz P × 27 | 317 | 1,073,090 (99.9993%) | 8 | 1.973 | 0.059 | 0.177 | 0.000 | 628.7 |
| Schwarz P × 64 | 364 | 2,526,566 (99.993%) | 183 | 4.698 | 0.118 | 0.465 | 0.144 | 1294.1 |

Across all 4.59M GPU insertions, **zero** sites failed orientation, stitching
or uncertain-predicate checks; all 193 fallbacks were walk-step limits (189)
or cavity sizes above 96 cells (4). On **Schwarz P × 64**, GPU kernels plus
transfers took **4.84 s** of the **9.07 s** hull fill; **3.44 s** (38%) was
single-threaded CPU `validate()` (`BTreeSet`) and `Hull::finish()` (sorting
16.31M tets and building the `BTreeMap` shell), and another **~24.1 s** in
the full pass was single-threaded CPU `regions::select`.

### Verification and returned mesh

Every CUDA run (warm-up and all timed trials, outside the timed interval)
passed both `verify_delaunay` (exact `robust::orient3d` and bidirectional
`robust::insphere <= 0` across every interior face — over 32M interior faces
on Schwarz P × 64) and the full solid audit (node coverage, positive physical
determinants, manifold interior incidence, exact oriented `skin.bin` match,
volume tolerance `1e-9` and minimum quality preservation), followed by
periodic cap translation and opposite-normal checks.

| Input | Native → final Tet4 | Hull Tet4 (hull faces) | Minimum | First percentile | Median | Rel. volume change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P × 1 | 189,873 → 189,896 | 254,761 (14,608) | 0.3849 | 0.5393 → 0.5470 | 0.7524 → 0.7625 | 4.2e-15 |
| Gyroid × 8 | 278,904 → 278,706 | 491,026 (11,936) | 0.2550 | 0.5030 → 0.5107 | 0.7302 → 0.7371 | 8.4e-15 |
| Schwarz P × 8 | 1,518,984 → 1,519,160 | 2,038,248 (58,432) | 0.3849 | 0.5393 → 0.5476 | 0.7524 → 0.7630 | 2.9e-14 |
| Gyroid × 64 | 2,231,232 → 2,229,708 | 3,940,068 (47,744) | 0.2550 | 0.5030 → 0.5110 | 0.7302 → 0.7372 | 4.5e-14 |
| Schwarz P × 27 | 5,126,571 → 5,127,156 | 6,879,267 (131,472) | 0.3849 | 0.5393 → 0.5479 | 0.7524 → 0.7631 | 1.6e-13 |
| Schwarz P × 64 | 12,151,872 → 12,153,248 | 16,306,624 (233,728) | 0.3849 | 0.5393 → 0.5480 | 0.7524 → 0.7632 | 2.1e-13 |

Returned element counts, convex-hull face counts and quality distributions
matched the serial control on all six cases. Host working-set peak stayed
within ~120 MiB of CPU (6,553 MiB vs 6,444 MiB on Schwarz P × 64).

---

## Previous measurement: discovery-only CUDA (19 December 2026)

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

## Discovery-only implementation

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

The optional `MESHERS_FP32_ORIENTATION` build adds a binary32 orientation
test with a double-precision fallback. In-sphere stays in double precision.
The [paired trials and build instructions](../../verification/resident.md)
explain why the default remains FP64.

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
The discovery-only route uses the node count divided by 512, rounded
down and clamped to 128–2,048. The resident route uses a wave limit of
the node count divided by 16, clamped to 4,096–65,536. Actual wave sizes
grow with the number of tetrahedra by default. The [GPU selector](regions.cu) uses
the same minimum quality gain as the [CPU selector](../../../crates/meshers-core/examples/schwarz_delaunay/regions.rs).
In audit mode the driver replays the CPU decision on the exact same
hull and checks every output cell in order after the timer stops.

CPU controls must match the ordered serial hull and output. GPU commits can
reorder cells, so the driver runs the local Delaunay and solid audits on
every resident trial. Check every node is used, all determinants are positive,
each interior face appears twice with opposite orientations and the oriented
exterior equals the expected skin. Require both outer periodic node maps
and translated coordinates to agree within 1e-12, no decrease in minimum
MMG quality beyond 1e-12 and relative volume change at most 1e-9. The driver
also records SHA-256 digests of both arrays. This test measures fixed-node
meshing. It includes no stiffness solve or new measurement of distance to
the analytic wall.

## Replay

Run from the repository root in an x64 Visual Studio developer shell with a
local Meshers release wheel. Use one numerical thread for the native cell.
Rust and SciPy request worker counts explicitly.
The example targets the RTX 5090 on Windows. The separate CUDA executable
uses CUB from the CUDA toolkit. The command below exercises all five
modes. Use `--modes cuda,cuda-regions` for the two GPU variants alone.

```powershell
$src = "benchmarks/schwarz-delaunay/resident"
New-Item -ItemType Directory -Force target/release
$env:CAVITY_LIB_DIR = (Resolve-Path target/release).Path
Push-Location target/release -ErrorAction Stop
try {
    nvcc -Xcompiler=/Zc:preprocessor -std=c++20 -O3 --fmad=false -arch=sm_120 --shared "../../$src/cavities.cu" "../../$src/regions.cu" -o cavities.dll
    if ($LASTEXITCODE) { throw "CUDA cavity build failed" }
} finally {
    Pop-Location
}
cargo build --locked --release --manifest-path "$src/Cargo.toml" --target-dir target
if ($LASTEXITCODE) { throw "Resident benchmark build failed" }
cargo test --locked --release --manifest-path "$src/Cargo.toml" --target-dir target
if ($LASTEXITCODE) { throw "Resident tests failed" }
$wheels = @(Get-ChildItem target/wheels/meshers-*.whl)
if ($wheels.Count -ne 1) { throw "Select one release wheel from this checkout" }
$wheel = $wheels[0].FullName
$env:OPENBLAS_NUM_THREADS = $env:MKL_NUM_THREADS = $env:OMP_NUM_THREADS = $env:RAYON_NUM_THREADS = "1"
foreach ($case in "schwarz_native", "gyroid_adaptive") {
    $sizes = if ($case -eq "schwarz_native") { 1,2,3,4 } else { 2,4 }
    foreach ($n in $sizes) {
        uv run --no-project --python 3.12 --with $wheel --with fedoo==1.0.0b2 --with pyvista --with psutil python demos/solver/schwarz_scaling.py "target/resident-commit/$case-$n" $case $n --modes serial,parallel,parallel16,cuda,cuda-regions
        if ($LASTEXITCODE) { throw "Resident study failed for $case at size $n" }
    }
}
```
