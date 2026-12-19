# Selecting Delaunay regions on the GPU

Moving region selection to CUDA cut the extra Delaunay pass from 18.26 s
to 6.54 s on Schwarz P × 64. Selection alone fell from 11.98 s to 0.30 s
on the same hull. The smaller Schwarz P and the held-out gyroid also ran
faster. These results cover one RTX 5090. The mode is opt-in in the
benchmark and leaves the library defaults unchanged.

## Time for the extra meshing pass

| Input | Nodes | Pass with CPU selection (s) | Pass with CUDA selection (s) | Speedup |
| --- | ---: | ---: | ---: | ---: |
| [Gyroid × 64](gyroid_adaptive-4.json) | 566,289 | 3.047 (3.033–3.110) | 1.627 (1.609–1.643) | 1.87× |
| [Schwarz P × 27](schwarz_native-3.json) | 1,075,150 | 6.757 (6.581–6.877) | 2.511 (2.455–2.565) | 2.69× |
| [Schwarz P × 64](schwarz_native-4.json) | 2,528,801 | 18.261 (17.934–18.567) | 6.539 (6.135–6.910) | 2.79× |

Both methods fill the convex hull with CUDA. The control is the unchanged
release executable and DLL from `a1f70a61`, which sort faces with four CPU
workers. The new `cuda-regions` mode sends the completed hull to a separate
GPU selector. Each entry gives the median and range of three fresh
processes. We alternated which method went first on successive rounds.
The clock includes CUDA initialization, hull construction, CPU repairs,
restoring node IDs, selection and transfers. Input generation, shared
k-d tree hints, file exchange and verification are outside the timer.

### Selection alone

| Input | CPU (ms) | GPU (ms) | Copies (ms) | Face sort (ms) | Other GPU stages (ms) | Device buffers (GiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gyroid × 64 | 1463.2 | 65.6 | 37.1 | 6.6 | 4.2 | 1.25 |
| Schwarz P × 27 | 4572.9 | 137.4 | 86.2 | 13.0 | 6.7 | 2.42 |
| Schwarz P × 64 | 11982.6 | 303.3 | 169.3 | 30.8 | 15.9 | 5.74 |

For these columns the CPU replays selection on the exact same hull after
the GPU timer stops. The GPU wall clock includes allocation and cleanup.
CUDA events measure uploads and downloads, radix sorting and the remaining
work, including synchronization. Each column has its own median. Device
memory counts explicit selector allocations, including CUB scratch. The
hull buffers have already been released. The raw child working-set peaks
also include verification and the CPU replay.

A separate Nsight Systems 2026.5.2 trace of Schwarz P × 27 recorded
131.9 ms inside the CUDA region selection range. Three uploads moved
410.0 MB in 35.7 ms and three downloads moved 164.1 MB in 43.6 ms.
The six synchronous copy calls occupied 99.6 ms of host time, including
waits. Allocating and freeing buffers took another 12.1 ms. The GPU spent
12.8 ms sorting faces, 2.6 ms joining components and 2.4 ms reducing
quality. We excluded this trace from the timing series.

The GPU still returns the hull to the CPU for deferred insertions and
node ID restoration. Selection then uploads physical points, original
cells and the repaired hull, and downloads the selected cells. On Schwarz
P × 64 the GPU selector allocated 5.74 GiB, compared with 1.26 GiB for
the hull stage. Peak host working sets were 5,195 MiB for the control
and 5,196 MiB with GPU selection, including audits.

Hull construction now takes a median 5.94 s of the 6.54 s pass. This
stage still includes CPU initialization and repairs. The three runs
with GPU selection deferred 191 to 349 insertions to the CPU. Profiling
hull construction offers more scope to save time than tuning the face sort.

## Which regions change

The [CUDA implementation](../regions.cu) emits the four oriented faces
of every original and candidate tetrahedron. CUB sorts by the three
vertex IDs. A thread handles each group of identical faces. The thread
pairs common faces of the same orientation across the two meshes, then
joins cells across remaining internal faces within each mesh. Any unmatched
face connects its region to the outside, which prevents replacement.
Atomic updates link higher roots to lower roots. No host loop is needed
to converge the connected components.

Each component has two minimum quality scores, one per mesh. The GPU computes
both in double precision on the original physical coordinates. Inverted cells
score zero. An interior component changes only when its candidate minimum
exceeds its original minimum by more than 1e-12. Near this cutoff, CPU
and device powers can round differently. If the gap to the cutoff is
within 32 double-precision machine epsilons, the driver reruns the CPU
selector on the whole hull. This guard leaves the acceptance threshold unchanged.
A stable compaction emits surviving original cells followed by accepted candidates.

## Correctness

All 18 timed runs passed the mesh audits. On each of the nine GPU
selection runs we replayed CPU selection on the same hull outside the
timer. The removed count and every ordered tetrahedron matched. No timed
run triggered CPU selection as a fallback.

Separate fills can change cell order. Each input produced one set of
tetrahedra across all six runs. To reproduce the set digest, sort each
tetrahedron's node IDs, encode each row as four little-endian 32-bit
integers, sort the 16-byte rows lexicographically and hash with SHA-256.

The selector tests compare complete and partial replacements, inverted
cells, 1,025 mixed regions across thread blocks and a gain at the rounding
guard. The first inversion fixture flipped just one cell and failed because
two neighbors then used the same face orientation. The tests now reject
that invalid input explicitly and check a consistently inverted candidate
separately. Compute Sanitizer memcheck reported zero errors on the four
release tests. We checked cap labels and opposite periodic triangles for
all three inputs. The Python driver also ran both modes four times each
on a freshly generated 42,320-node Schwarz P cell. All eight runs passed.

| Input | Final Tet4 | Exterior triangles | Minimum MMG | First percentile | Median | Max. relative volume change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Gyroid × 64 | 2,229,708 | 748,192 | 0.2550 | 0.5110 | 0.7372 | 4.5e-14 |
| Schwarz P × 27 | 5,127,156 | 658,044 | 0.3849 | 0.5479 | 0.7631 | 1.6e-13 |
| Schwarz P × 64 | 12,153,248 | 1,485,536 | 0.3849 | 0.5480 | 0.7632 | 2.1e-13 |

The runs reuse frozen meshes, node order, boundary labels, periodic pairs
and point-location hints from the [resident study](../2026-12-19-commit/).
Before each series we checked the input digests. Each run checked positive
orientation on physical coordinates, opposite interior face incidence,
oriented exterior triangles, node coverage, volume and quality. The hull
audit checked local Delaunay predicates on the 2⁻⁴⁰ grid. No returned element
scored below 0.2. These are fixed-node comparisons on repeated unit cells.
We did not repeat the analytic wall-distance study or solve an FEA problem.

## Replay

Follow the [build and input instructions](../README.md#replay). Use
`--modes cuda,cuda-regions` to compare selectors in the current executable.
For the historical control, keep the executable at `a1f70a61` beside its own
DLL, point both builds at the same frozen inputs and run the following
commands in alternating order. Each invocation writes its own output to
the input directory, so save the digests before running the next one.

```powershell
$case = "target/resident-commit/schwarz_native-3"
& $control $case cuda 4 65536 audit
& target/release/resident.exe $case cuda-regions 4 65536 audit
```

To capture the separate Nsight Systems trace, run the GPU executable
without audits on Schwarz P × 27 and inspect the `CUDA region selection`
NVTX range.

```powershell
nsys profile --trace=cuda,nvtx --sample=none --cpuctxsw=none --export=sqlite -o regions target/release/resident.exe $case cuda-regions 4 65536 skip
```

Schwarz P × 64 also uses a maximum wave length of 65,536. Gyroid × 64 uses
35,393. The machine was a Core Ultra 9 285K with 24 logical CPUs and
68,062,457,856 bytes of RAM, Windows 11 Pro x86-64 build 26200, RTX 5090
with 32 GB and driver 621.40. Rust 1.99.1 release with thin LTO, MSVC 14.44,
CUDA 13.5.37 targeting sm_120 with fused multiply-add disabled. The
measurements are from 19 December 2026 on this one configuration.
