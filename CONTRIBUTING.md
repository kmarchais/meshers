# Contributing to Meshers

Start with a mesh that fails a check or a profile that shows where time or memory goes. Keep the input, commit, settings and replay command. State what a successful result must preserve before tuning.

## Choose a benchmark

| Change | What to compare |
| --- | --- |
| Tet10 Jacobians, Delaunay filters or face ordering | Run the [numerical and topology checks](benchmarks/verification/README.md#replay). Review the arithmetic assumptions before updating a source digest. |
| Implicit meshing or adaptation | Run the [seven regression fixtures](docs/site/performance.md#pull-request-gates). Inspect wall and cap errors, volume, element counts and the poorest elements alongside time and peak memory. |
| CPU scheduling | Compare the old and new defaults with a serial run and explicit worker counts on the same input. Follow the [CPU scaling study](benchmarks/cpu-scaling.md). The regression fixtures pass `threads=1` to `meshers.generate`, so they cannot validate automatic selection. |
| CAD meshing | Use the same [STEP or IGES fixtures](benchmarks/cad/README.md) and physical units. Check face tags, signed volume and distances to the original CAD surfaces. Include unsupported shapes and budget failures. |
| Solver accuracy | Follow the [elasticity convergence example](docs/site/solver-verification.md) or [Schwarz P comparison](demos/solver/release-wheel/schwarz-matched-cost-20261118/README.md). Hold the geometry, material, loads, boundary conditions and reference solution fixed. |

A fixed element count lets you compare throughput. To compare the cost of a physical result, choose an error tolerance and find the fastest setting on each route that meets it. Include generation, repair, export, assembly and solve time. Report the element formulation, free degrees of freedom and peak memory.

## Check the result

- **Inspect the exported mesh.** A thin feature can disappear even when the remaining faces fit closely. Measure the distance from the mesh to the solid and back. Record the sampling rule and count. Check orientation, labels, periodic pairs and the curved mapping for higher-order elements. See [quality and limits](docs/site/quality.md).
- **Repeat the comparison.** Follow the [local comparison protocol](docs/site/performance.md#run-a-local-comparison) on an idle machine. Alternate baseline and candidate runs. Report medians and variation, hardware, software versions, requested and actual worker counts, and the backend that ran. Keep failed runs in the results.
- **Check a second case.** Before changing a default, test a geometry you did not use for tuning. Include regressions in the PR even when they fall within CI limits. Link the raw results and replay command.

The [Microgen F-rep workflow](.github/workflows/frep.yml) checks four cases after VTU export. Select **Run workflow** and choose **inventory** for the full set. Its artifact records geometry checks, rejected inputs and audit errors.

## Choose CI coverage

Pull requests to `main` normally run 11 jobs. Linux checks the Rust core, the C interface and Python 3.11 and 3.15. Windows and macOS run Python 3.11, including the geometry and solver checks. Coverage, performance, experimental bindings, the F-rep audit and the documentation build also run.

Add the `full-ci` label to run all 33 jobs immediately and on later pushes. Use it for platform-specific code outside the [automatic triggers](tools/ci_matrix.py). Changes to packaging, the native CAD bridge, the C interface or CI itself select the full matrix automatically. This adds Windows and macOS Rust, C and Python 3.15 checks, plus builds and installation tests for the release wheels and source distribution.

Documentation-only PRs run matrix selection and the quality and documentation job. Pushes to `main` keep the full suite and publish the documentation.

## Build and test

Use Python 3.11+, uv, Rust 1.95+ and a C++17 compiler. Set up the [Open CASCADE SDK](crates/meshers-cad/README.md) for CAD and the Python extension. Run these commands from the repository root.

```sh
uv sync --locked --all-packages --group docs
uv run ruff check
uv run ruff format --check
uv run ty check
uv run pytest crates/meshers-python/tests tools/tests
cargo fmt --all -- --check
cargo test --locked --workspace --release
uv run --group docs python tools/build_docs.py
```

See the [build guide](docs/site/contributing.md) for Clippy, wheels and documentation previews, the [C and C++ guide](crates/meshers-capi/README.md) for linking examples, and the [release checklist](docs/site/release.md) for the full test suite.
