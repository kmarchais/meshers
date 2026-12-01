# Cap spacing at fixed curved Tet10 accuracy

On the Ryzen 7 7730U, coarsening the native prism cap to 1.125 mm with three axial layers passed the release and independent rotation in both formats. The release IGES screen selected settings by audited pipeline time. The table compares the fastest passing three-worker median measured for each route on each exchange. Energy errors are relative to the analytic manufactured solution. Holdout Gmsh times come from the earlier 0.9 mm controls.

| Exchange | Native spacing/layers | Gmsh mm | Native / Gmsh pipeline s | Native / Gmsh energy error % |
|---|---|---:|---|---|
| Release STEP | 1.125/3 | 0.98 | 2.124 / 2.389 | 0.492 / 0.489 |
| Release IGES | 1.125/3 | 0.98 | 2.137 / 2.349 | 0.492 / 0.499 |
| Holdout STEP | 1.125/3 | 0.9 | 2.140 / 3.021 | 0.455 / 0.490 |
| Holdout IGES | 1.125/3 | 0.9 | 2.241 / 2.987 | 0.467 / 0.486 |
| Aligned STEP | 1.3/1 | 1.1 | 0.634 / 1.781 | 0.402 / 0.487 |
| Aligned IGES | 1.3/1 | 1.11 | 0.637 / 1.786 | 0.402 / 0.467 |

Aligned IGES Gmsh medians at 1.1 and 1.11 mm round to the same millisecond. Both release-selected Gmsh settings (0.95 and 0.98 mm) exceeded 0.57% on both holdout formats. The prior 0.9 mm setting passed all six exchanges. Native used 7,755 free DOFs on release versus 6,639–6,702 for Gmsh, despite its shorter pipeline. The aligned native setting used 1,272 free DOFs. These timings cover one host.

The four records preserve 198 workers, including 68 misses. Each release campaign repeated both selected settings three times on six exchanges. Each aligned campaign repeated both on aligned STEP and IGES. Acceptance requires converged sampled geometry, maximum bidirectional face distance at most 0.015 mm, energy error at most 0.5%, and quadrature change below 0.0001.

## Replay

Use the public prism layer option, independent rotation fixtures, single-thread environment and manufactured load documented in [the layer study](notch-layers.md). With that Python environment active, run from the checkout root. The JSON files preserve screen workers at repeat zero and individual timings for repeats one through three.

```bash
for scope in release aligned refined-release refined-aligned; do
    flags=(--cap-screen)
    [[ $scope == *aligned ]] && flags+=(--aligned)
    [[ $scope == refined-* ]] && flags+=(--refine)
    qrun -l "Cap spacing $scope" --progress report --interrupt restart --check-start 12 -- python demos/solver/cad_notch_layers.py "$HOLDOUT_FIXTURES" "2026-12-01-cap-$scope.json" "${flags[@]}"
done
```
