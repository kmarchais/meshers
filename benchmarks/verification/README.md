# Which Meshers decisions can we certify?

19 December 2026 · Initial Meshers revision `7b138414dea60c77f785f417b75d018c665c484a`

Meshers now normalizes the axes before checking a curved tetrahedron. This catches two invalid elements that previously passed because of underflow. The [full CUDA study](resident.md) kept FP64 as the default after testing mixed orientation in the insertion loop. The proof tools run separately from the library.

## Curved tetrahedra

Use the usual ten nodes of the reference tetrahedron and evaluate this map at each node.

```text
x = 2^600  (r − 8s)
y = 2^-538 (2s + t)
z = 2^-538 (2t + r(1 − r))
```

The four vertices alone have positive orientation. The exact curved determinant is (16r − 4) × 2⁻⁴⁷⁶. It is negative on r < 1/4. The determinant fits in binary64, but two terms in the cross product round to zero before multiplication by the large first row. The original helper returned true for this map. The normalized helper rejects it. The same issue affects an affine inverted cell with the last parenthesis replaced by 2t + r. These are constructed inputs to the helper. We have no evidence that normal Microgen meshes reach these scales.

Elevation and fitting now use the same local coordinates for the sampled ratio and the whole-cell bound. The minimum ratio remains 10⁻³. The absolute guard for normalized mixed products is 2⁻³². It can conservatively reject shapes extremely close to singularity. As before, an inconclusive curvature proposal triggers backtracking. The volume integral restores the combined binary exponent after quadrature. Physical nodes never move during normalization.

1. For each physical axis, subtract node zero. Choose the binary exponent of the largest absolute difference so the scaled maximum is in [0.5, 1). A zero axis cannot certify a positive determinant. A nonfinite result fails the check. For a very large difference, including overflow, first multiply the original coordinates by 1/8 and repeat the subtraction. For a subnormal maximum, raise all differences by a factor of 2¹⁰²² before extracting the exponent.
2. The exact scaled differences have magnitude at most one. Under round-to-nearest the subtraction contributes at most 2⁻⁵⁴ absolute error after scaling. Subnormal differences of binary64 inputs are exact multiples of the smallest subnormal. Scaling by a power of two is exact except for subnormal rounding. In the large-axis branch any rounding when multiplying by 1/8 is also at subnormal scale and is further reduced by normalization. The corner certificate allows total input error of 2⁻⁵³. Each exact corner entry has at most one nonzero vertex contribution with coefficient ±1 or ±3, and two edge terms with coefficient ±4. Its magnitude is at most 11. The certificate gives error at most 2⁻⁴⁷.
3. Exact entries vary affinely. Their magnitudes stay at most 11 under bisection. The midpoint certificate allows stored magnitudes up to 12 and adds at most 2⁻⁴⁹ per level. After 20 levels the accumulated error is at most 2⁻⁴⁷ + 20 × 2⁻⁴⁹ < 2⁻⁴⁴. This also justifies the stored magnitude bound at the next level.
4. The row certificate gives at most 2⁻³² absolute error on each mixed determinant. Multilinearity writes the determinant anywhere in a child as a convex combination of 64 corner-row products. If all 64 computed products exceed the guard strictly, the whole child has positive determinant. Both children must pass after a split.

The test driver compiles the current Rust helpers and compares their decisions with a second evaluation using exact rational subtraction and division by each axis maximum, rounded once. It checks the input error premise against exact differences for every coordinate. A digest forces review when that arithmetic changes. Gappa and Coq check the three numerical inequalities. The scaling argument, shape-function coefficients and induction above connect them to the code. This is a sufficient condition for local orientation, with no claim about global intersections or solver accuracy.

### Integrated volume

The five-point rule integrates the cubic determinant exactly in real arithmetic. The Rust implementation evaluates it in binary64. For each of the five points and three derivative directions, [the entry generator](tests/bounds.py) keeps the Rust summation order. Translation removes node zero. Only one other vertex and five edges can contribute to an entry. Each certificate includes rounding of the 1/6 coordinates, gradient coefficients, products and sums. With the same coordinate assumptions as above, the exact entry has magnitude at most 11 and the error is at most 2⁻⁴⁴.

The row certificate then gives a determinant error of at most 2⁻³². Each exact determinant has magnitude at most 6 × 11³. [The volume certificate](tests/tet10/Volume.g) covers both rounded weights, the five products, sequential addition and division by six. The resulting **absolute error is at most 2⁻³³ in normalized volume units**. This gives no relative accuracy guarantee for a nearly flat cell. Restoring the combined exponent multiplies the bound by the same power of two when scaling is exact. Overflow and rounding into the subnormal range lie outside this certificate.

Gappa emits the rewrite `x/6 − y/6 = (x − y)/6` as a hypothesis. The [certificate driver](tests/bounds.py) turns it into a lemma that Coq proves by distributivity over the reciprocal. The driver rejects certificates with any remaining hypotheses.

The [independent integral](tests/tet10.py) converts the original nodes to exact rationals and constructs a quadratic Bernstein control net. Each Jacobian row is affine in the four barycentric coordinates. Expanding its determinant gives 64 terms. For each triple of barycentric indices, the integral is the product of the factorials of their multiplicities divided by 6!. This check uses neither the quadrature nodes nor the weights. The replay compares the normalized Rust volume with the integral, then checks exponent restoration separately.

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

The [boundary proof](tests/boundary.rs.in) checks the loop extracted from the Rust boundary function. It assumes equal keys occur in one contiguous run and every face has three distinct indices. The scan terminates, stays in bounds and succeeds exactly when each run contains one face or two faces of opposite winding. On success it returns every singleton in scan order with its original orientation. Each error requires a witness of a bad pair or a run of at least three. Four new mutation checks change the returned winding, invert the parity test, accept a nonmanifold face or prevent the loop from advancing.

The wrapper moves the Delaunay argument destructuring into the function, tags the two boundary errors and adds proof annotations. A digest flags changes to key construction, face collection and sorting, which remain outside the proof. The [differential test](tests/boundary_check.rs) runs those steps too. It compares the full Rust function with a separate ordered map using alternating vertex omission and cyclic orientation. The Abaqus proof covers only the lookup. The proofs do not establish that tetrahedra have positive physical volume, that they never overlap or that an exported file carries the intended labels.

The [Rattle experiment](rattle/README.md) checks face incidence independently on the reported surface and the cell faces. It runs separately from CI.

## Checks on the pinned build

The Linux checks ran on Ubuntu 26.04.1 x86-64, Ryzen 7 7730U, 16 logical CPUs and 31,715,784 KiB of reported RAM. We used six proof workers, Rust 1.100.1, Verus 0.2026.12.13.c2ee748, GCC 15.2, Python 3.12.16, uv 0.13.6, Gappa 1.6.0 and Coq 8.20.1 with the Gappa 1.7.0 and Flocq 4.2.1 libraries.

- Verus verified eight items and rejected eight mutations. The complete Rust boundary function agreed with the independent oracle on all 1,742,521 ordered lists of up to three tetrahedra on five node IDs. The test also covers 125 face keys and a 512-cell mesh.
- Coq checked 182 certificates across 159 grid intervals, four FP32 bounds and 19 Tet10 bounds. Gappa could not establish either deliberately weakened filter or the volume bound after changing a quadrature weight from 0.45 to 0.4.
- The scalar C++ replay used `-O2 -ffp-contract=off`. All accepted signs agreed with the independent oracle. The raw FP64 orientation determinant gave 382 wrong signs on the 2,753 controls. The FP64 filter deferred 1,157 orientation calls and 183 in-sphere calls.
- The normalized checker passed all 44 analytical and rejection cases. The original helper rejected 14 valid extreme-scale cases and accepted the two invalid maps above. Both checks passed every one of the 7,398 cells returned by the periodic gyroid fixture, including its 4,960 curved edges. It uses a 10³ grid over [−0.5, 0.5]³, band [−0.55, 0.55], geometric tolerance 0.1, one optimization pass and one worker.
- The debug test profile passed 127 core tests, one Schwarz example test and 21 I/O tests. The existing ignored wedge research test needs an external seed and output location. On Windows, all ten quadratic tests passed in release mode.

## Release wheels on 19 December 2026

All 11 [release fixtures](../../docs/site/performance.md#release-suite-and-public-history) passed on both systems. Within each system, every measured pair agreed exactly on node and cell counts, integrated volume, reported surface error and all seven quality statistics. The Tet10 gyroid had 70,403 cells, 116,856 nodes and volume 0.32356325426535737. Its linear parent had a surface error estimate of 0.00137909 and MMG quality of 0.3140 minimum, 0.5725 at the fifth percentile and 0.8553 median. Those parent metrics cannot detect a fold inside a curved cell.

| Tet10 gyroid | Original seconds | Normalized seconds | Median change | Median peak RSS in MiB, original / normalized |
|---|---:|---:|---:|---:|
| [Windows runs](2026-12-19-windows.json) | 0.766 (0.752–0.810) | 0.772 (0.763–0.787) | +0.8% | 57.54 / 57.51 |
| [Linux runs](2026-12-19-linux.json) | 1.210 (1.188–1.263) | 1.242 (1.201–1.267) | +2.6% | 79.19 / 79.14 |

Times are medians with observed ranges. The ranges overlap. The other ten fixtures use linear elements. Their median times changed by −1.6% to +2.3% on Windows and −8.5% to +4.6% on Linux. No median peak RSS grew by more than 1.2%.

The original build used commit `03cb37df59b5d92f0e50a51f7287a68217e8e77f`. The recorded `head_ref` is Git tree `64662369e304b92d7fe43af98595caa41074f13c`, formed by applying just the four Rust files for [quadratic elements](../../crates/meshers-core/src/quadratic.rs) to that commit. Both builds used locked release wheels, maturin 1.15.0 and NumPy 2.2.6. Run the [local comparison](../../docs/site/performance.md#run-a-local-comparison) with `--suite release`. Fixture version 5 uses one numerical thread, one warm-up pair and five measured pairs in alternating order, each run in a fresh process.

- Windows 11 Pro x86-64 build 26200, Core Ultra 9 285K, 24 logical CPUs, 64 GiB installed RAM, Rust 1.99.1, MSVC 14.44, OCCT 8.0.2 and CPython 3.12.15.
- Ubuntu as above, OCCT 7.9.2 and CPython 3.12.16. Both raw files include OS-reported RAM, native binary hashes and individual measurements.

The laptop was on a balanced power plan. The other Windows workstation was unreachable and no macOS runner was available. These configurations have no new measurements. This comparison covers mesh generation only.

### Fitting and export

We also generated two meshes with each Linux wheel in a fresh process. Both used binary64, order two, a single worker, bounds [−0.5, 0.5]³ and geometry tolerance 1. The [SHA-256 digests](2026-12-19-curved.json) of the NumPy arrays in C order matched across builds for points, connectivity, surface faces, boundary tags and all three periodic pair arrays. The volumes matched exactly.

- The [fitted periodic gyroid](../../crates/meshers-python/tests/test_curved_fit.py) used a 9³ grid, band [−0.55, 0.55] and one optimization pass. It returned 6,008 cells and 11,857 nodes. The reported minimum sampled Jacobian ratio changed from 0.1755690493915552 to 0.17556904939155485 after evaluating the diagnostic in local coordinates.
- The [sphere](../../crates/meshers-python/tests/test_curved_volumes.py) used radius 0.4, a 6³ grid and no optimization. It returned 936 cells and 1,657 nodes. Its integrated volume was 0.26802718, 0.021% below 4πr³/3.

All seven tests in those two files passed with the candidate wheel. They include reading VTKHDF back with PyFive and checking integrated volumes against analytic mappings.

## CUDA replay on 19 December 2026

The isolated orientation speedup motivated a [full cavity test](resident.md). We kept FP64 for in-sphere. Tighter in-sphere bounds reduced retries, but the timing effect depended on the point set. No GPU change is enabled in the mesher.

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
