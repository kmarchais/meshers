# Lower-error elasticity on the stair, triangular-hole prism and twin-bore plate

On STEP, both meshers reached 0.1% relative energy-norm error on the two planar solids using straight-sided quadratic tetrahedra. Meshers reached 0.480% strain-energy error and 4.56% ligament stress error on the twin-bore plate using linear tetrahedra. The comparison reuses the saved geometry, loads and independent references from the [coverage study](study.md).

## Cost at the same accuracy target

Entries give native Meshers / Gmsh HXT. Each pair uses the fewest cells among the passing STEP settings tested for that route, formulation and target. The 0.1% comparison tested one spacing per route and geometry. The minimum cost at that tolerance remains open. For each selected setting the time is the median of three isolated STEP workers, all on the committed benchmark runner. All three reproduced the element count and energy error. The two planar solids use an exact manufactured displacement. The plate uses the curved, independently refined plane-strain reference.

| Geometry and limit | FEA element | Spacing (mm) | Elements | Energy error (%) | Audited total (s) |
| --- | --- | ---: | ---: | ---: | ---: |
| Rotated stair, 2% | Tet4 | 0.285 / 0.14 | 179,784 / 791,220 | 1.838 / 1.928 | 7.073 / 36.839 |
| Triangular-hole prism, 2% | Tet4 | 0.13 / 0.081 | 314,694 / 526,178 | 1.942 / 1.929 | 11.576 / 26.635 |
| Rotated stair, 0.5% | Tet10 | 1.5 / 0.9 | 1,584 / 4,007 | 0.399 / 0.464 | 0.459 / 1.099 |
| Triangular-hole prism, 0.5% | Tet10 | 0.9 / 0.52 | 1,387 / 2,781 | 0.497 / 0.495 | 0.349 / 0.766 |
| Rotated stair, 0.1% | Tet10 | 0.65 / 0.36 | 18,840 / 50,007 | 0.067 / 0.084 | 3.144 / 10.331 |
| Triangular-hole prism, 0.1% | Tet10 | 0.34 / 0.21 | 19,683 / 32,915 | 0.078 / 0.081 | 3.085 / 6.283 |
| Twin-bore plate, 0.5% energy, 5% stress | Tet4 | 1.5 / 1.5 | 80,110 / 96,671 | 0.480 / 0.493 | 5.559 / 8.489 |

The native methods were `orthogonal` on the stair and `lattice-prism` on the other parts. On the plate, Meshers used 1.5 mm bulk spacing, a 0.0027 mm chord tolerance and rim growth 0.54. HXT used 1.5 mm bulk spacing, a 0.30 mm wall size and a 2 mm transition. The sampled maximum centerline gap was 0.606602 / 0.610599 mm, against 0.606602 mm in CAD. Ligament stress errors were 4.564% / 4.740%. The whole-solid inset stress samples gave 6.41% / 6.55% RMS error. HXT had the higher fifth-percentile shape score on triangles touching CAD edges in all three tightest-target pairs. Each route also passed the sampled two-sided face distance, signed volume, orientation, incidence, trimmed-face adjacency and solver-read label checks.

| Geometry and limit | Solution nodes | Free DOFs | Generate parent (ms) | Assemble (ms) | Solve (ms) | Peak worker (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rotated stair, 2% | 33,644 / 141,749 | 79,542 / 335,556 | 110.7 / 2649.8 | 1185.6 / 6007.3 | 589.7 / 4985.1 | 1,737 / 6,192 |
| Triangular-hole prism, 2% | 58,007 / 97,210 | 141,759 / 215,223 | 254.1 / 1916.5 | 2063.4 / 3930.8 | 967.0 / 2264.0 | 2,700 / 4,290 |
| Rotated stair, 0.5% | 2,811 / 7,153 | 4,539 / 10,905 | 30.7 / 66.7 | 97.8 / 265.5 | 30.6 / 85.3 | 464 / 510 |
| Triangular-hole prism, 0.5% | 2,416 / 5,249 | 4,068 / 6,819 | 13.9 / 46.5 | 87.0 / 174.3 | 20.8 / 41.5 | 467 / 493 |
| Rotated stair, 0.1% | 28,455 / 76,008 | 66,015 / 170,010 | 39.7 / 303.9 | 898.1 / 3107.1 | 984.9 / 3477.7 | 694 / 1,145 |
| Triangular-hole prism, 0.1% | 29,504 / 51,470 | 69,564 / 107,766 | 43.4 / 204.4 | 964.6 / 1688.1 | 868.7 / 1660.5 | 709 / 888 |
| Twin-bore plate, 0.5% energy, 5% stress | 16,961 / 21,049 | 48,989 / 60,502 | 171.0 / 1414.7 | 536.6 / 705.4 | 542.6 / 841.0 | 917 / 1,028 |

Totals include parent mesh generation, CAD checks, surface readback, assembly, solve and error evaluation. Quadratic totals also include building the higher-order space and checking its tagged Tri6 skin. Generation alone measures the Tet4 parent for both routes. The timed interval excludes worker startup, the preliminary OCC reference inspection and the independent reference solve. The raw records include mesh shape distributions, the separate quadratic setup time and the residual of each solve.

## How the accuracy changed

The linear control changes the mesh spacing while keeping the original Tet4 element. At 2% the triangular-hole prism is cheaper with Meshers, although HXT has the slightly lower achieved error. On the twin-bore plate, resolving the rim locally reduces both energy and stress error. Two coarser native trials at 66,171 and 69,639 cells met the stress target and missed the energy target.

On the planar parts, the quadratic comparison keeps the Tet4 corner mesh from each engine. Both get one shared node at the midpoint of each edge and the same quadratic displacement basis. All boundary degrees of freedom receive the prescribed cubic displacement. The mapping remains affine and the planar faces coincide with the parent skin. On the original 1,584-cell native stair this took error from 8.69% to 0.399%. On the original 2,729-cell prism it took error from 9.27% to 0.299%. These decreases come from the displacement basis. The production CAD methods still return the measured Tet4 parents for these settings.

The cubic field is `uₓ = 10⁻⁴(x − cₓ)³` mm with zero transverse displacements. The material has Lamé constants λ = μ = 1 MPa, equivalent to E = 2.5 MPa and ν = 0.25. The body force balances the prescribed field. Every boundary displacement is fixed. Both formulations use the same diagonally preconditioned CG solve and degree-five energy-error integration. The quadratic worker checks shared midside node identities, whole-cell Jacobian positivity and the original face tags after VTKHDF readback. A separate scikit-fem P2 assembly with a sparse direct solver reproduced the relative energy errors on four coarse STEP meshes within 10⁻¹¹ absolute. The [plate tension setup](study.md#thin-ligament-under-tension) defines the physical boundary conditions, material, 2,048 ligament probes and reference refinement.

The plain skew plate was a transfer check at its earlier passing spacings. The quadratic energy error was 0.297% for Meshers and 0.092% for HXT. The follow-up on the [triangular-hole holdout](oblique-holdout/diagonals.md) also records the earlier Tet4 regression against the previous native build.

## Saving the solver mesh

The benchmark can reconstruct the exact connectivity used for the solve. From the repository root, add `demos/solver` and the repository root to the Python module search path. With the CAD and solver dependencies installed, choose a row from `selected_step_settings` and pass its settings through the same construction used by the workers. This example exports the 0.1% stair mesh and its tagged skin.

```python
import json
from pathlib import Path

from cad_generalization import _quadratic_space, _run_mesh

archive = Path("benchmarks/cad/generalization/2026-12-04-low-error.json")
settings = json.loads(archive.read_text())["selected_step_settings"]
case = next(c for c in settings if c["route"] == "orthogonal" and c["energy_limit"] == 0.001)
mesh, _ = _run_mesh(Path(case["input"]), case, case["size_mm"])
if case.get("quadratic_space"):
    mesh = _quadratic_space(mesh)
mesh.write_vtkhdf("volume.vtkhdf")
mesh.write_vtkhdf("surface.vtkhdf", surface=True)
```

## Reproduction and coverage

The archive contains 101 workers. 86 met their requested targets and 15 missed a target. Every selected setting passed once on IGES as well. The HXT triangular-hole IGES route sews the saved face set before meshing. The STEP inputs need no repair. Gmsh 4.15.2 used HXT with one thread and seed 1. All timings are from the Ryzen 7 7730U Mini with 16 logical CPUs and 30.25 GiB OS-visible memory on x86-64 Linux. Other machines have no execution route from this checkout and remain pending. The 11 release fixtures reproduced their archived numerical metrics.

Use the release extension and the [reference generation and dependency setup](study.md#measurement-and-replay). From the repository root, replay the selected workers with the archived plan and the same reference file. The `confirmation` phase runs IGES once and STEP twice. The `step_repeat` phase supplies the third STEP timing.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
archive=benchmarks/cad/generalization/2026-12-04-low-error.json
qrun -l 'Replay lower-error CAD comparisons' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_generalization.py "$archive" repeats.json --phase confirmation --ligament-reference ligament-reference/plane-0.27.npz
```

[Worker records, mesh settings, release controls and independent solver checks](2026-12-04-low-error.json)
