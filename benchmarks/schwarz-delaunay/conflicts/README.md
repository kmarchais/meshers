# Delaunay conflict detection with CubeCL

On an RTX 3070 Ti Laptop GPU, the [Rust kernels](src/kernels.rs) matched
[native CUDA](native.cu) on seven waves from two periodic solids. The
largest wave took **5.9% less time with CubeCL** when we submitted 64
replays before waiting. Waiting after every replay reversed the result.
CubeCL took **18.8% longer** on that same wave.

Keep native CUDA in the resident loop. It needs the current wave's
counters before committing changes and sizing the next wave. The most
useful next experiment is to keep that feedback on the device. Simply
submitting 64 dependent mesh updates at once would use stale topology.

## What we measured on 19 December 2026

Each entry gives **native CUDA / CubeCL** in microseconds per wave.
Lower is better. Both 64-replay columns use the same frozen wave, advance
the ownership stamp on each replay and read back results once at the end.
The last column measures throughput on repeated data.

| Solid | Wave | Candidates | Conflict retries | Single replay | 64, wait each | 64, wait once |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Schwarz P | 0 | 572 | 202 | 82 / 201 | 86 / 147 | 67 / 82 |
| Schwarz P | 124 | 8,310 | 3,689 | 251 / 668 | 215 / 339 | 190 / 212 |
| Schwarz P | 159 | 16,394 | 7,314 | 408 / 790 | 353 / 579 | 323 / 331 |
| Schwarz P | 233 | 65,536 | 29,909 | 1,410 / 1,496 | 1,347 / 1,601 | 1,315 / 1,238 |
| Gyroid | 0 | 574 | 197 | 78 / 186 | 75 / 145 | 65 / 82 |
| Gyroid | 120 | 8,278 | 3,864 | 256 / 415 | 198 / 298 | 176 / 201 |
| Gyroid | 156 | 16,531 | 7,765 | 434 / 818 | 387 / 549 | 347 / 349 |

The [raw pairs, hashes and configuration](2026-12-19.json) cover three
fresh release processes per capture. Each process ran two warm-up pairs
and 12 measured pairs per schedule, alternating which backend ran first.
The table reports the median of 36 values for each backend. We timed
host dispatch, device execution and completion waits. JIT compilation,
allocation, input upload, result download and verification were outside
the timer.

On wave 233, CubeCL won 36 of 36 pairs with one wait per batch and
0 of 36 with a wait after each replay. The single-replay measurements
varied much more. CubeCL won 16 of 36 there. The six smaller waves
all favoured native CUDA by median time, with only a 0.6% gap on the
largest gyroid batch. Each size represents one captured wave, so these
data cannot define a general crossover size.

In a separate Nsight Systems 2026.5.2 trace of wave 233, median GPU
durations with a wait after each replay were 583 / 534 µs for claims
and 728 / 688 µs for resolution. The medians with one wait per batch
were within 1 µs of those values. Each profile included 768 measured
launches per kernel per backend per 64-replay schedule. The device work
favoured CubeCL in both cases. The additional cost arose outside the
two kernels. The trace alone cannot apportion that cost among runtime
dispatch, driver scheduling and host waits.

## What counts as a conflict

The [resident implementation](../resident/cavities.cu) claims cells
during cavity discovery and checks conflicts before staging replacement
tetrahedra. We split out just the two integer operations in both versions.
Neither replay constructs a mesh or measures full Delaunay fill time.

1. For each candidate, atomically maximize the owner of every cavity
   cell with `stamp - candidate_index`. Earlier candidates win ties
   for a cell. Even candidates that lose elsewhere publish their claims.
2. Defer empty plans. Retry a candidate if a higher-priority claim touches
   its cavity or a neighbour across an exposed face. The remaining
   candidates may proceed to staging, which can still fail independently.

The [CPU reference](src/wave.rs) visits candidates in priority order
and tests membership against earlier cavities. After each timed interval
we checked every final owner and decision against this reference. We also
checked each wave's retry total against the original fused CUDA kernel.
All 116,195 candidates agreed. Of 52,940 conflicts, 25,464 came solely
from exposed neighbours. One candidate deferred and 63,254 could proceed.
The fixture covers a partial block, a 96-cell plan, all four face bits,
an unmarked face and claims made by losing candidates.

Both implementations used 32 threads per block, 97 u32 words per plan
and eight per cell. The capture preserves live records, original slot
numbers and adjacency. Unused vertex words are zero in the replay.
All arithmetic for conflict detection is integer. The native fills
kept FP64 geometry and their existing predicate checks. Metal remains
untested. Start there with these same integer decisions and keep
orientation and in-sphere tests on a verified precision path.

## Captures and machine

We used the [fixed inputs](../resident/2026-12-19-hull/README.md)
and resident code at `7e3786dd` with shuffle seed 3179, four repeats per
axis, four workers, 16,384 bootstrap insertions and a 75% retry target.
The native fills passed the hull Delaunay audit, CPU region comparison,
positive-volume, face incidence, node coverage and oriented boundary
checks. Schwarz P produced 12,153,248 Tet4 from 2,528,801 sites. Gyroid
produced 2,229,708 Tet4 from 566,289 sites. These checks cover the
capture runs only. We did not measure solver error.

The system ran Windows 11 Pro x86-64 build 26300 on a Core i7-12700H
with 20 logical CPUs and 34,070,847,488 bytes of RAM. The RTX 3070 Ti
Laptop GPU had 8 GiB and driver 591.44. We used AC power and Ultimate
Performance. The RTX 5090 was busy during this study.

Rust 1.99.1 release, MSVC 14.44 and CUDA 13.4.59 built the binaries.
The capture DLL used NVCC with `--fmad=false`. Both replay paths used
NVRTC 13.1.115 targeting `sm_86` and the same driver. The initial NVRTC
13.4 probe failed because this driver rejected its PTX. We used an
isolated 13.1 compiler for both paths. The benchmark has its own Cargo
workspace and lockfile. Meshers acquires no CubeCL dependency.

## Reproduce

Follow the [resident build and input instructions](../resident/README.md#replay)
to prepare the two four-period inputs. Use separate scratch copies of
the inputs because the resident executable writes hull and output files
there. In an x64 Visual Studio developer shell, build a **separate**
capture DLL next to a copy of the resident executable. Choose the
architecture for your device. This example uses the laptop.

```powershell
$src = (Resolve-Path benchmarks/schwarz-delaunay/resident -ErrorAction Stop).Path
$out = (New-Item -ItemType Directory -Force target/conflict-capture -ErrorAction Stop).FullName
Copy-Item target/release/resident.exe $out -ErrorAction Stop
Push-Location $out -ErrorAction Stop
try {
    nvcc -Xcompiler=/Zc:preprocessor -std=c++20 -O3 --fmad=false -arch=sm_86 -DMESHERS_CAPTURE_CONFLICTS --shared "$src/cavities.cu" "$src/regions.cu" -o cavities.dll
    if ($LASTEXITCODE) { throw "Conflict capture build failed" }
} finally { Pop-Location }
foreach ($case in "schwarz_native-4", "gyroid_adaptive-4") {
    $inputDir = (Resolve-Path "target/resident-commit/$case" -ErrorAction Stop).Path
    $cap = if ($case -eq "schwarz_native-4") { 65536 } else { 35393 }
    $dir = New-Item -ItemType Directory "$out/$case" -ErrorAction Stop
    Push-Location $dir.FullName -ErrorAction Stop
    try {
        & "$out/resident.exe" $inputDir cuda-regions 4 $cap audit --bootstrap 16384 --retry-percent 75
        if ($LASTEXITCODE) { throw "Capture failed" }
    } finally { Pop-Location }
}
```

The [capture hook](capture.cuh) saves the first waves reaching 1, 8,192,
16,384 and 65,536 candidates before commit. Gyroid never reaches the
last threshold. Slot allocation can differ between fills. Use identical
files for the two backends. The binary snapshots stay local.

Put a driver-compatible NVRTC and its builtins on the process search
path. For the laptop we used the following process-local override and
kept the toolkit headers. Run it in the shell that will launch the
benchmark if you need the same compiler.

```powershell
$find = "from importlib.metadata import distribution; d=distribution('nvidia-cuda-nvrtc'); print(next(d.locate_file(f).parent for f in d.files if f.name=='nvrtc64_130_0.dll'))"
$nvrtc = uv run --no-project --python 3.14 --with nvidia-cuda-nvrtc==13.1.115 python -c $find
if ($LASTEXITCODE -or !$nvrtc) { throw "NVRTC lookup failed" }
$env:PATH = "$nvrtc;$env:PATH"
```

Run from the repository root. Without arguments the executable checks
the GPU fixture. Each file argument adds one replay and prints three
JSON lines. The raw data records the process order for all three passes.

```powershell
$bench = "benchmarks/schwarz-delaunay/conflicts"
cargo test --locked --release --manifest-path "$bench/Cargo.toml"
if ($LASTEXITCODE) { throw "Conflict tests failed" }
cargo build --locked --release --manifest-path "$bench/Cargo.toml" --target-dir "$bench/target"
if ($LASTEXITCODE) { throw "Conflict benchmark build failed" }
$exe = "$bench/target/release/conflicts.exe"
& $exe
if ($LASTEXITCODE) { throw "GPU fixture failed" }
$study = Get-Content "$bench/2026-12-19.json" -Raw -ErrorAction Stop | ConvertFrom-Json -ErrorAction Stop
foreach ($pass in $study.replay.process_order) {
    foreach ($file in $pass) {
        & $exe "$out/$file"
        if ($LASTEXITCODE) { throw "Replay failed" }
    }
}
```
