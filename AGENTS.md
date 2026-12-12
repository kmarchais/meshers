# Working on Meshers

Meshers generates and adapts meshes for finite element analysis. The primary workload is Microgen's implicit solids, including periodic TPMS and graded fields. Judge changes by the cost of resolving a physical problem to a stated accuracy.

## What to measure

Choose the checks that exercise the change. State the acceptance criteria before tuning. Keep failed and over-budget cases in the results.

- **Geometry and labels.** Measure boundary distance in both directions and signed volume by component or material. Check retained features, mapped caps, periodic seams and solver labels. For sampled checks, give the sampling rule and count.
- **Mesh quality.** On final coordinates, check orientation and conformity, including the curved mapping for higher-order cells. Report the worst value, the poor end of the distribution and the count below the chosen quality threshold. Count elements and nodes.
- **Performance.** Compare the same physical geometry, backend, seed and repair settings. Report end-to-end time, peak memory, repeat count and run-to-run variation. Record the requested and actual worker counts. Label fixed-count and fixed-error comparisons separately.
- **FEA.** State the load, material, boundary conditions, element formulation, solver settings, reference solution and error tolerance. Compare free degrees of freedom, assembly time and solve time at the same accuracy.

Run the release fixtures and comparative FEA studies on every available, compatible configuration. Record any pending or unsupported runs alongside the completed ones. Capture CPU model, logical CPU count, physical RAM, OS and architecture when a benchmark runs. Publish dated configuration snapshots and numerical settings. Keep hostnames, local account paths and queue identifiers private. Record a new snapshot after a configuration change.

## How to make changes

Start with a reproducible discrepancy or profile on a pinned build. Preserve the failing input, baseline and replay command. Check the proposed change against an independent measurement and a case outside the tuning set before changing defaults. Record regressions in any of the competing goals. Reuse existing fixtures, solver studies and release benchmarks.

Preserve node ordering, material and face labels, boundary conditions and periodic pairs through adaptation and export. Test what the downstream solver reads. Keep diagnostics consistent with the returned mesh after fitting or repair.

CAD/BRep, triangle and quad surfaces, tetrahedra and hex cells are part of the intended scope. Identify which input and element combinations work in the installed build and which are research prototypes. For printing or visualization, state the separate acceptance criteria.

Use the development commands in [CONTRIBUTING.md](CONTRIBUTING.md) and the [performance protocol](docs/site/performance.md). Send heavy builds, sweeps and solver comparisons through the shared compute queue described in Kevin's machine instructions.

## Reviewing changes

- For a stacked PR, review the diff from its merge base and check which commits would reach `main`. Flag unrelated changes and dependencies that need a separate decision.
- Match benchmark results to the code, inputs and settings under review. Check which path actually ran. A fixture pinned to one worker cannot verify automatic thread selection.
- When a default changes, compare the old and new defaults on the same input. Report changes in time, peak memory and mesh quality together, including regressions within the CI limits.
