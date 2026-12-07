# Resolving the ligament between two circular bores

The two-bore plate has a 0.606602 mm ligament. At the previous passing lattice setting, the widest of nine measured centerline gaps was 0.640290 mm. Sampling the closest points of the two CAD rims brought all nine gaps within 10⁻¹⁰ mm of the CAD value on both STEP and IGES. The mesh needed 217 more Tet4s at the same settings. Ligament stress error fell from 7.47% to 6.99%, and energy error rose from 1.924% to 1.981%.

With explicit `rim_growth`, the lattice sampler checks pairs of disjoint full circular rims whose separation is smaller than the bulk size. Open CASCADE finds the closest points on the imported trims. The sampler preserves the CAD seam, adds the interior closest points, and subdivides each intervening arc by its length. It skips an added point if it would make an arc shorter than half the target spacing or the CAD modeling tolerance. The gap measurement applies to the centerline at the nine probe heights. Between samples, each wall still follows straight chords.

## Stress and geometry on the same solid

The [twin-bore tension study](study.md#thin-ligament-under-tension) defines the material, displacement boundary conditions, reference refinements and stress probes. The limits are 2% strain-energy error and 12% relative RMS stress error in the ligament. The workers also check two-sided CAD distance, volume, face adjacency, positive cells, surface incidence and tags read from VTKHDF. Each row below passed those checks. Times are medians of three fresh STEP workers. HXT used Gmsh 4.15.2, seed 1 and one thread.

| STEP setting | Tet4s | Free DOFs | Energy error | Ligament stress RMS | Widest sampled gap (mm) | CAD-edge Tri3 p05 | Audited (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Parent lattice, 2.5 mm bulk | 8,952 | 5,809 | 1.924% | 7.47% | 0.640290 | 0.862 | 1.682 |
| Revised lattice, 2.5 mm bulk | 9,169 | 5,939 | 1.981% | 6.99% | 0.606602 | 0.862 | 1.669 |
| HXT, 39 curvature segments | 10,208 | 7,327 | 1.910% | 7.06% | 0.626543 | 0.892 | 2.194 |
| HXT, 64 curvature segments | 23,454 | 16,681 | 1.219% | 6.00% | 0.617358 | 0.915 | 3.526 |

Both lattice settings used a 0.025 mm sag tolerance and rim growth of 0.5. Both HXT settings used 2.6 mm bulk spacing. The revised lattice used 2,207 nodes and took 32.6 ms to generate, 63.2 ms to assemble and 29.7 ms to solve. Its peak was 566 MiB. HXT with 39 curvature segments used 2,715 nodes and took 113.7, 77.1 and 43.4 ms respectively, with a 589 MiB peak. IGES gave the same cell counts, gap and errors for these two settings. The audited times were 1.672 s and 2.163 s. The denser HXT control reduced stress and energy error and gave the best low-end edge-triangle quality in this comparison.

A separate size screen retained every miss. At 2.6 mm bulk, 0.021 mm sag and 0.78 rim growth, 9,123 cells passed on both formats. The cheaper 8,239-cell setting reproduced the centerline gap but missed the energy limit. The screen ran each setting once per format.

## Transfer and replay

An independent rotated three-bore fixture checks two different ligament directions on both caps in STEP and face-set IGES. A trial that used analytic circle parameters passed STEP and missed an expected point by 0.034 mm on IGES, where the exporter represented the circles as splines. Locating the closest points on the actual trimmed edges passed both formats. The CAD and solver suites passed 222 tests with one skip. On the combined build, all 11 release fixtures reproduced their numerical metrics. Replays of the graded STEP skew plate and the lattice IGES twin-bore plate matched the archived geometry and FEA results. [Holdout construction and test](../../../crates/meshers-python/tests/test_cad_profile.py) · [Discarded analytic-circle trial](analytic-rim-trial.patch)

The dated workers record the package hashes, solver settings, CPU, logical CPU count, memory, OS and architecture. All timings are from the Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB OS-visible RAM on x86-64 Linux. Other configurations remain pending.

Use the release build and the [reference generation command](study.md#measurement-and-replay). Run from the repository root, with the CAD and solver dependencies installed.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
archive=benchmarks/cad/generalization/2026-12-04-bore-clearance.json
qrun -l 'Repeat bore clearance and tension' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py "$archive" repeats.json --phase confirmation --ligament-reference ligament-reference/plane-0.27.npz
```

Use the `screen` phase for the size screen. To replay `analytic_trial`, apply the trial patch to this revision in a separate checkout. [Worker records](2026-12-04-bore-clearance.json) · [Parent results](2026-12-04-generalization.json)
