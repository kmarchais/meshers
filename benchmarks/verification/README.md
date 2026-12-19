# Which Meshers decisions can we certify?

19 December 2026 · Meshers revision `7b138414dea60c77f785f417b75d018c665c484a`

The most important result is a reproducible false acceptance in the binary64 Tet10 positivity check. An extreme difference between axis scales can erase a fold. The independent normalized check catches it. The shipping mesher, its thresholds and its dependencies are unchanged.

## Curved tetrahedra

Use the usual ten nodes of the reference tetrahedron and evaluate this map at each node.

```text
x = 2^600  (r − 8s)
y = 2^-538 (2s + t)
z = 2^-538 (2t + r(1 − r))
```

The four vertices alone have positive orientation. The exact curved determinant is (16r − 4) × 2⁻⁴⁷⁶. It is negative on r < 1/4. The determinant fits in binary64, but two terms in the cross product round to zero before multiplication by the large first row. The production helper returns true. The same issue affects an affine inverted cell with the last parenthesis replaced by 2t + r. These are constructed inputs to the helper. We have no evidence that normal Microgen meshes reach these scales.

The test driver compiles the original Rust corner construction, cross and dot products and subdivision search. A second call uses normalized coordinates and an absolute guard of 2⁻³². A source digest forces review when that arithmetic changes. The test only certifies a positive result. An unresolved sign, a collapsed axis or an exhausted search budget cannot certify the element.

1. For each physical axis, subtract the first node and divide by the largest absolute difference on that axis, using exact rational arithmetic on the supplied binary64 values. Reject nonfinite points and zero scales. Round each ratio once. The three positive scale factors preserve the determinant sign. The calculation never forms their floating-point product. It cannot recover differences already lost when the input was stored.
2. Each exact normalized corner entry has at most one nonzero vertex contribution with coefficient ±1 or ±3, and two edge terms with coefficient ±4. Its magnitude is at most 11. The corner certificate bounds the error including conversion by 2⁻⁴⁸.
3. The exact entries vary affinely. Their magnitudes stay at most 11 under bisection. The midpoint certificate allows stored magnitudes up to 12 and adds at most 2⁻⁴⁹ per level. After 20 levels the accumulated error is at most 2⁻⁴⁸ + 20 × 2⁻⁴⁹ < 2⁻⁴⁴. This also justifies the stored magnitude bound at the next level.
4. The row certificate gives at most 2⁻³² absolute error on each mixed determinant. Multilinearity writes the determinant anywhere in a child as a convex combination of 64 corner-row products. If all 64 computed products exceed the guard strictly, the whole child has positive determinant. Both children must pass after a split.

Gappa and Coq check the three numerical inequalities. The scaling argument, shape-function coefficients and induction above connect them to the code. This is a sufficient condition for local orientation, with no claim about global intersections or solver accuracy.

## Delaunay signs

The inputs are integer grid coordinates after the resident study rounds physical coordinates multiplied by 2⁴⁰. Each input and each difference must have magnitude at most 2⁵³. Translation in binary64 is then exact. The largest absolute difference s is either zero or in [1, 2⁵³]. For zero all determinants vanish. Exact axis-aligned coplanarity has a separate zero return in the orientation filter.

For each exponent from 0 through 52, split the interval from 2ᵉ to 2ᵉ⁺¹ at 1.25 and 1.5 times 2ᵉ. In each interval [L,H], let s range independently over the interval and the coordinates over [−H,H]. Gappa bounds the error in the degree-three orientation and degree-five in-sphere expressions by the **computed** limits 10⁻¹¹s³ and 10⁻¹²s⁵, including rounding of constants and threshold products. Only strict comparisons certify signs. The orientation sentinel 2 and the in-sphere sentinel 0 request an adaptive retry.

The experimental fast path rescales the translated vectors by a common positive power of two in binary64 before casting to binary32. With nonzero s the scaled maximum is in [0.5, 1). The scaling is exact under the grid limits. Gappa includes the input casts and intermediate rounding. A strict pass above 2⁻¹⁸ for orientation or 2⁻¹⁴ for in-sphere certifies the sign. Otherwise the original FP64 filter decides whether to retry on the CPU.

The second experiment tightens the in-sphere test for a smaller scaled maximum u. Three more certificates cover all inputs in [−u,u] at the respective upper endpoints. The generated CUDA code compares the unrounded binary64 maximum against these exact dyadic endpoints before choosing a limit.

| Scaled maximum | In-sphere limit |
|---|---:|
| u ≤ 5/8 | 2⁻¹⁷ |
| 5/8 < u ≤ 3/4 | 2⁻¹⁶ |
| 3/4 < u ≤ 7/8 | 2⁻¹⁵ |
| 7/8 < u ≤ 1 | 2⁻¹⁴ |

The models assume round-to-nearest ties-to-even in source order without contraction, reassociation or flushing subnormals. Source checks cover the two CUDA helper blocks, FP32 implementation, grid expression and documented build flags. A change to a helper requires a manual review of its translation to Gappa. The proofs do not cover the compiler, the unfiltered walk heuristic, conflict resolution or a whole triangulation.

## Topology

The Verus harness reads the current Rust bodies of `tet_faces`, Delaunay `faces` and `face_parity`. The first two must implement the alternating oriented boundary of a tetrahedron, in opposite face index orders. The third must agree with the increasing cycles of three distinct indices. Swapping two indices must reverse parity. The harness also reads the Abaqus side table and checks the inverse map from solver side to omitted corner.

The wrapper moves the Delaunay argument destructuring into the function and adds contracts. The Abaqus proof covers the lookup. File writing, mesh-wide connectivity and the caller's choice of corner remain outside the proof. Four mutations reverse each kind of face, break parity or swap two side numbers. Each must fail its postcondition.

## Checks on the pinned build

The Linux checks ran on Ubuntu 26.04.1 x86-64, Ryzen 7 7730U, 16 logical CPUs and 31,715,784 KiB of reported RAM. We used six proof workers, Rust 1.100.1, Verus 0.2026.12.13.c2ee748, GCC 15.2, Python 3.12.16, uv 0.13.6, Gappa 1.6.0 and Coq 8.20.1 with the Gappa 1.7.0 and Flocq 4.2.1 libraries.

- Verus verified five functions and rejected four mutations. Coq checked 166 certificates across 159 grid intervals, four FP32 bounds and three Tet10 bounds. Gappa could not establish either deliberately weakened filter.
- The scalar C++ replay used `-O2 -ffp-contract=off`. All accepted signs agreed with the independent oracle. The raw FP64 orientation determinant gave 382 wrong signs on the 2,753 controls. The FP64 filter deferred 1,157 orientation calls and 183 in-sphere calls.
- The normalized checker passed all 44 analytical and rejection cases. The original helper rejected 14 valid extreme-scale cases and accepted the two invalid maps above. Both checks passed every one of the 7,398 cells returned by the periodic gyroid fixture, including its 4,960 curved edges. It uses a 10³ grid over [−0.5, 0.5]³, band [−0.55, 0.55], geometric tolerance 0.1, one optimization pass and one worker.
- The debug test profile passed 125 core tests, one Schwarz example test and 21 I/O tests. The existing ignored wedge research test needs an external seed and output location.

## CUDA replay on 19 December 2026

Take the orientation path forward to a full cavity test. Keep FP64 for in-sphere. Tighter in-sphere bounds reduced retries, but the timing effect depended on the point set. No GPU change is enabled in the mesher.

The two traces contained 258,370 calls. Across those calls and 5,506 controls, all three GPU runs had zero incorrect accepted signs and zero differences from the original filter decisions, including retry sentinels. Both traces deferred two orientations and 16 in-sphere calls each to the CPU. The controls deferred 1,157 and 183 respectively. No timings below include the CPU work.

| Predicate and bound | Trace | FP32 passes | FP64 µs | Mixed µs | Time change | Faster pairs |
|---|---|---:|---:|---:|---:|---:|
| Orientation | Schwarz P | 65,284 / 65,307 | 116.98 | 106.07 | −9.3% | 15/16 |
| Orientation | Gyroid | 71,851 / 71,875 | 128.17 | 116.06 | −9.4% | 13/16 |
| In-sphere, uniform | Schwarz P | 50,414 / 57,433 | 233.47 | 279.60 | +19.8% | 0/16 |
| In-sphere, uniform | Gyroid | 57,263 / 63,755 | 258.39 | 305.41 | +18.2% | 0/16 |
| In-sphere, scaled | Schwarz P | 54,983 / 57,433 | 232.78 | 238.97 | +2.7% | 5/16 |
| In-sphere, scaled | Gyroid | 61,904 / 63,755 | 257.77 | 245.32 | −4.8% | 9/16 |

We profiled the unchanged FP64 kernel separately, checked all signs, warmed both kernels and timed 16 paired batches in alternating order with CUDA events. Values are median microseconds per launch over 24 launches per batch. A launch uses 128 threads per block and replays the same trace 32 times with separate output slots. Repeated inputs can stay in cache. The table uses the final harness, with the orientation results from the scaled run. The initial uniform experiment saw 24.5% and 17.7% more in-sphere time. The [raw pairs, profiles and trace digests](2026-12-19-gpu.json) include that run and the repeat.

Hardware and build settings were an RTX 5090 with driver 621.40, Core Ultra 9 285K, 24 logical CPUs, 64 GiB RAM, Windows 11 Pro 10.0.26200 x86-64 and nvcc 13.5.37 with `-O3 -std=c++20 --fmad=false --ftz=false -arch=sm_120`. This study measured one GPU configuration. It does not estimate end-to-end meshing time.

## Replay

The [verification workflow](../../.github/workflows/verification.yml) pins the Verus distribution by SHA-256. It runs on relevant changes and can be dispatched manually. On Linux, put Verus, its matching Rust toolchain, Gappa, Coq with the Gappa and Flocq libraries, a C++20 compiler and uv on PATH. Use the repository root as the working directory.

```sh
uv run --no-project --python 3.12 benchmarks/verification/tests/verify.py --workers 2
```

To reproduce the separate CUDA experiment, first record the queries on Linux. Transfer the resulting cases directory unchanged to a CUDA developer environment if needed. The replay needs nvcc and a compatible host compiler. Select the appropriate compute capability.

```sh
uv run --no-project --python 3.12 benchmarks/verification/tests/capture.py target/verification/cases
uv run --no-project benchmarks/verification/tests/gpu.py target/verification/cases target/verification/uniform.json --arch sm_120 --uniform
uv run --no-project benchmarks/verification/tests/gpu.py target/verification/cases target/verification/adaptive.json --arch sm_120
```

The GPU trace uses a temporary instrumented build of the single-worker Meshers Delaunay insertion loop. The generator keeps eight unit cube corners and adds sites up to 1,024 points from a Schwarz P or gyroid band with |field| ≤ 0.1 and seed 5719. It records the actual walk and cavity predicate arguments, reversing the Rust argument swap for in-sphere. Every sign is computed independently by a signed permutation expansion in arbitrary-precision integers. The additional 2,753 controls per predicate use seed 3179 and include near-coplanar and near-cospherical configurations. Replay measures isolated predicates on these queries. It excludes transfers, adaptive CPU retries, mesh construction and FEA.
