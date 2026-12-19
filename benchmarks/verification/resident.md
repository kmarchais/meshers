# Mixed-precision orientation in the resident mesher

19 December 2026 · [Input and audit protocol](../schwarz-delaunay/resident/README.md#input-and-verification) · [Raw runs, hashes and settings](2026-12-19-resident.json)

Keep the FP64 default. An isolated orientation replay took about 9% less time with a binary32 first pass. Across full insertions, the change in median pass time was smaller than the spread of repeated runs and went in opposite directions on Schwarz P and gyroid.

## Fixed-node results

We reused the stored inputs from the resident study, including seed 3179, insertion order, hints, tags and periodic pairs. The period count is per axis. The pass includes initialization, hull construction, restoring node IDs and region selection. Input generation, audits, writing and hashing are outside that timer. Values are medians with the observed range in seconds. Peak working sets cover the entire process, including audits.

| Case | Nodes | FP64 pass | Mixed pass | Change | Peak MiB, FP64 / mixed |
|---|---:|---:|---:|---:|---:|
| Schwarz P, 2³ | 323,513 | 1.067 (1.029–1.082) | 1.052 (1.045–1.076) | −1.4% | 759.6 / 760.0 |
| Gyroid, 2³ | 72,321 | 0.636 (0.627–0.644) | 0.644 (0.637–0.648) | +1.3% | 277.3 / 277.3 |
| Gyroid, 4³ | 566,289 | 1.304 (1.283–1.339) | 1.321 (1.305–1.366) | +1.3% | 1,286.5 / 1,286.6 |

Each case used one warm-up pair and six measured pairs in alternating order. Every trial ran in a new process. The Rust executable was identical for both DLLs. We checked the SHA-256 of every fixture input before running it. The two DLLs differ by the `MESHERS_FP32_ORIENTATION` compiler definition. It enables the [verified filter](README.md#delaunay-signs) in hull conflicts and replacement-cell orientation checks. An undecided sign runs the existing double-precision filter, including its exact coplanarity check and CPU retry convention. In-sphere and the walk heuristic remain double precision.

## Acceptance checks

All 42 trials passed the local Delaunay audit and reproduced the CPU selector's decision on the same hull. Each audit required every node to be used, positive final determinants, opposite interior incidences and the expected oriented skin. We checked all three periodic translations and matched the cap triangles including winding. The wall labels and pair arrays are unchanged inputs. Ordered output hashes vary with parallel slot allocation. Equal quality summaries do not establish identical connectivity.

| Case | Tet4 | Boundary faces | Volume | Minimum / p01 / median MMG |
|---|---:|---:|---:|---:|
| Schwarz P, 2³ | 1,519,160 | 213,544 | 4.000000041 | 0.3849 / 0.5476 / 0.7630 |
| Gyroid, 2³ | 278,706 | 97,944 | 2.850839863 | 0.2550 / 0.5107 / 0.7371 |
| Gyroid, 4³ | 2,229,708 | 748,192 | 22.806718900 | 0.2550 / 0.5110 / 0.7372 |

Counts and the three reported quality statistics agreed across all trials for each case. No element scored below 0.2. The minimum had to stay within 10⁻¹² of the native minimum or improve. Maximum relative volume change from native was below 4.5 × 10⁻¹⁴ against a 10⁻⁹ limit. This fixed-boundary experiment did not remeasure analytic wall distance or solve an FEA problem.

## Reproduction

The workstation ran Windows 11 Pro x86-64 build 26200 on a Core Ultra 9 285K with 24 logical CPUs, 64 GiB RAM, an RTX 5090 with 32 GiB and driver 621.40. Rust 1.99.1 release used thin LTO. CUDA 13.5.37 targeted sm_120 with MSVC 14.44, contraction off and subnormal results enabled. CUDA handled every insertion after the serial bootstrap except recorded CPU retries. We requested four repair workers. No wave required the four-worker repair pool, which starts above 32 deferred sites. All actual repairs were serial.

Start with the [resident build and fixtures](../schwarz-delaunay/resident/README.md#replay). In an x64 Visual Studio developer shell, put copies of the release executable beside the two DLLs. Compile both with the documented flags, adding `--ftz=false` to both and `-DMESHERS_FP32_ORIENTATION` to the mixed build only. The driver expects the original study's inputs and results manifest in each case directory. It copies inputs into scratch space before each comparison.

```powershell
$study = "target/resident-commit"
$env:OPENBLAS_NUM_THREADS = $env:MKL_NUM_THREADS = $env:OMP_NUM_THREADS = $env:RAYON_NUM_THREADS = "1"
uv run --no-project --python 3.12 --with numpy==2.2.6 --with psutil benchmarks/verification/tests/resident.py target/variants target/paired "$study/schwarz_native-2" "$study/gyroid_adaptive-2" "$study/gyroid_adaptive-4"
```

The two subdirectories of the variants directory are `fp64` and `mixed`. The [driver](tests/resident.py) records every run, including warm-ups at repeat zero. The raw comparison file groups common metrics once per case. Its columns list gives the order of the per-trial values.
