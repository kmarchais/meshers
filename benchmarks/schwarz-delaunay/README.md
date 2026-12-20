# Parallel Delaunay on the Schwarz P solver mesh

The [larger periodic study](resident/README.md) moves cavity construction and
conflict detection to CUDA and tests up to 64 joined Schwarz P cells.
See the [revision map](resident/revisions.md) to replay the recorded builds.

## Measurements on 18 December 2026

A separate instrumented build of the four-worker algorithm at `91526657`
recorded 3,085,831 cell visits in 43,388 point-location walks, about 71 per
walk. The cavity searches visited 1,831,479 cells including the starting
cells. That suggested finding a nearby vertex before each walk.

### Replaying the same 42,320 nodes

| Method | Hint preparation (ms) | Rust hull (ms) | Complete extra pass (ms) | Range of complete pass (ms) |
| --- | ---: | ---: | ---: | ---: |
| 1 CPU worker | — | 677.8 | 891.5 | 770.5–919.1 |
| 4 CPU workers | — | 332.4 | 554.3 | 499.4–558.4 |
| 4 workers with CPU k-d tree | 40.9 | 263.5 | 540.0 | 490.1–1,080.6 |
| 4 workers with CUDA search | 11.7 | 255.9 | 506.3 | 467.6–784.3 |

Each timing column gives an independent median of five interleaved runs.
The complete pass includes region selection. The CUDA route saved 48 ms
against the ordinary parallel walk at the median. It beat both four-worker
controls in four paired rounds and lost to both in the fifth. The first
CUDA hint call took 116.8 ms including initialization. The large spread
matters for a one-off request. All 24 outputs, including warm-ups, had
identical ordered connectivity. [Individual timings](2026-12-18/replay.json)

### Solver results

All three runs passed the 1% energy threshold. Keep the native workflow
as the default. The extra pass improved typical element shape, but the
minimum stayed the same and the energy discrepancy changed by only
0.0031 percentage points. Neither run with the extra pass finished
sooner than the native run. One solve series per route gives a correctness
check and a cost breakdown. It cannot establish a timing advantage.

| Solver input | Tet4 | MMG p01 / median | Energy discrepancy | Generate + I/O (s) | Assembly (s) | CG (s) | Total (s) | Peak (MiB) |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Native](2026-12-18/native.json) | 189,873 | 0.5393 / 0.7524 | 0.7077% | 5.23 | 0.94 | 64.12 | 77.10 | 1,090 |
| [Parallel](2026-12-18/parallel.json) | 189,896 | 0.5470 / 0.7625 | 0.7045% | 5.51 | 1.11 | 66.49 | 79.95 | 1,092 |
| [CUDA-assisted](2026-12-18/cuda.json) | 189,896 | 0.5470 / 0.7625 | 0.7045% | 5.31 | 1.07 | 65.47 | 78.59 | 1,210 |

The CPU and CUDA variants replaced 11,774 cells with 11,797 from the
254,761-cell temporary hull. Their ordered solver inputs and stiffness
tensors matched exactly. All three meshes had MMG minimum 0.3849, zero
cells below 0.2, one component of volume 0.5000000052 and 1,270 / 1,265 /
1,264 periodic node pairs along x / y / z. The largest sampled distance was
0.0003873 from mesh to reference and 0.0002393 in reverse. All 1,999
material probes agreed. The records give sample counts by face.

The solver had 115,782 free DOFs under strain control and 115,788 under
stress control. CG sums the twelve linear solves. Total includes generation,
export, readback, geometry audit, assembly, solver checks and postprocessing.
The memory column is the Python process peak working set. It excludes device
memory and the separate Rust process. The fresh CUDA process spent 118 ms
on its first hint call. Its complete extra pass took 564 ms, compared with
560 ms for the parallel CPU process.

### Configuration and scope

Intel Core Ultra 9 285K, 24 logical CPUs, 68,062,457,856 bytes RAM,
Windows 11 Pro x86-64 build 26200. RTX 5090, driver 621.40, CUDA 13.5.37,
sm_120. Rust 1.99.1 release, thin LTO. Local Meshers 0.4.1 release wheel,
Python 3.12, Fedoo 1.0.0b2, NumPy 2.5.5, SciPy 1.18.1, PyVista 0.49.3,
VTK 9.7.2. The worker counts refer to explicitly sized Rayon pools.
The study did not record per-thread utilization.

Only the RTX 5090 configuration ran the full comparison. The RTX 3070 Ti
laptop was on its Balanced power plan. The RTX 2060 system was unreachable
and unavailable for remote heavy GPU runs. The Apple and integrated AMD
configurations lack CUDA. CPU-only replication on those systems remains
pending. No release defaults changed.

## What changes in the solver input

Start from the [candidate wheel test](../../docs/site/performance.md#candidate-wheel-fea-gate).
The scalar field is the sum of the three coordinate cosines with period one.
The cube spans −0.5 to 0.5 on each axis. The negative phase occupies half
the cube. The adaptive Tet4 generator uses 24 background cells per direction,
minimum length 0.002, maximum length 0.032, adaptation tolerance 0.0003,
four adaptation iterations and one numerical thread.

The [Rust experiment](../../crates/meshers-core/examples/schwarz_delaunay.rs)
shuffles the existing nodes with seed 3179. It builds a temporary Delaunay
hull on a binary grid with spacing 2⁻⁴⁰. The hull also fills the void.
Using the full hull as the solver mesh would change the physical problem.

To isolate replacements, pair each old oriented face with its counterpart
in the hull. Join neighbouring tetrahedra across the remaining internal
faces of each mesh. An unmatched face disqualifies its entire connected
region. Within each closed region, use the new cells only if they have
positive determinants on the original coordinates and the minimum mean
ratio improves by more than 1e-12. This is a fixed-node comparison.
The resulting mesh can retain non-Delaunay cells.

### Admission criteria

Reopen both VTKHDF exports. Check node order, connectivity, oriented skin,
face labels and the three periodic pair maps. Apply the [geometry audit](../../demos/solver/periodic_geometry.py)
including positive volumes, conformity, a single solid, periodic face matches,
material probes, 1% volume tolerance, 0.002 sampled wall and cap distance in
both directions, MMG minimum 0.1 and separate 250,000 node and cell limits.
The temporary hull has a separate limit of 750,000 tetrahedra.

The [Fedoo check](../../demos/solver/fedoo_homogenization.py) uses periodic
linear isotropic elasticity with Young's modulus 2.5 and Poisson ratio 0.25.
It solves six engineering strain cases and six stress controls in double
precision using Jacobi-preconditioned CG with relative and absolute tolerances
of 1e-12 and 1e-14. The maximum absolute generalized eigenvalue of the symmetric
stiffness difference relative to the [frozen Tet10 reference](../../demos/solver/release-wheel/schwarz-reference.json)
must stay within 1%. This measures agreement with that reference.

## CPU and CUDA search

Each worker plans its insertion on a shared snapshot. Sites in a batch can
start near a previously inserted vertex. For site *i*, search the largest
power-of-two prefix of length at most *i* − 16. The first 17 sites use
vertex zero. The CPU control builds one SciPy k-d tree per prefix.
[CUDA](hints.cu) assigns one block to each query and reduces squared distances
in double precision. This brute-force search takes quadratic work and linear
memory. The device returns only vertex IDs. All geometric predicates,
conflict resolution, connectivity and FE solves run on the CPU.

The replay checks nearest distances against the CPU tree and checks the
ordered output hash on every pass. It runs one warm-up and five timed rounds,
reversing the method order each round. The adapter clock includes binary
file exchange, subprocess startup, hint generation, transfers, the hull and
region selection. The fill clock covers the Rust triangulation alone.

## Replay

From the repository root, use a release wheel from this checkout and a
CUDA development shell. The commands below target an RTX 5090 on Windows.
Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and RAYON_NUM_THREADS
to one. The Delaunay worker pool explicitly requests one or four workers.

```powershell
cargo build --locked --release --example schwarz_delaunay
if ($LASTEXITCODE) { throw "Delaunay example build failed" }
New-Item -ItemType Directory -Force target/schwarz
nvcc -std=c++20 -O3 -arch=sm_120 --shared benchmarks/schwarz-delaunay/hints.cu -o target/schwarz/hints.dll
if ($LASTEXITCODE) { throw "CUDA hint build failed" }
$wheels = @(Get-ChildItem target/wheels/meshers-*.whl)
if ($wheels.Count -ne 1) { throw "Select one release wheel from this checkout" }
$wheel = $wheels[0].FullName
foreach ($mode in 'native', 'parallel', 'cuda', 'replay') {
    $folder = if ($mode -eq 'replay') { 'native' } else { $mode }
    uv run --no-project --python 3.12 --with $wheel --with fedoo==1.0.0b2 --with pyvista --with psutil python demos/solver/schwarz_delaunay.py "target/schwarz/$folder" $mode
    if ($LASTEXITCODE) { throw "Schwarz P study failed in $mode mode" }
}
```
