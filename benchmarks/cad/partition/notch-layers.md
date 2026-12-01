# Directional layers in the curved notch, 2026-12-01

On release-rotated IGES, three axial layers passed the 0.5% energy and 0.015 mm geometry limits at 0.8 mm cap spacing. They cut the native count from 27,783 to 15,435 free displacement DOFs. Gmsh at 0.9 mm passed with 8,796. Two native layers missed by 0.0058 percentage points. All five layer counts gave the same maximum sampled boundary distance to the reported precision, 0.0000150 mm.

| Release IGES screen | Free DOFs | Energy error |
|---|---:|---:|
| Native, 1 layer | 3,087 | 1.470% |
| Native, 2 layers | 9,261 | 0.506% |
| Native, 3 layers | 15,435 | 0.320% |
| Native, 4 layers | 21,609 | 0.252% |
| Native, 5 layers | 27,783 | 0.218% |
| Gmsh, 0.8 mm | 11,271 | 0.358% |
| Gmsh, 0.9 mm | 8,796 | 0.425% |
| Gmsh, 1.0 mm | 5,685 | 0.539% |
| Gmsh, 1.1 mm | 4,806 | 0.588% |
| Gmsh, 1.2 mm | 3,702 | 0.703% |

## Repeated passing settings

Each timing and peak RSS is the median of three fresh workers. Pipeline seconds include CAD import, generation, export and geometry checks, assembly, solve, and energy verification. Process seconds also include Python startup, imports and exit.

| IGES orientation and setting | Free DOFs | Energy error | Generate ms | Assemble s | Solve s | Pipeline s | Process s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Release, native 3 layers | 15,435 | 0.320% | 10.6 | 1.002 | 0.159 | 4.09 | 5.22 | 526 |
| Release, Gmsh 0.9 mm | 8,796 | 0.425% | 77.8 | 0.655 | 0.063 | 2.94 | 4.08 | 524 |
| Independent rotation, native 3 layers | 14,670 | 0.249% | 10.4 | 0.984 | 0.149 | 3.92 | 5.02 | 524 |
| Independent rotation, Gmsh 0.9 mm | 9,018 | 0.486% | 75.8 | 0.666 | 0.061 | 2.99 | 4.11 | 525 |
| Original, native 1 layer | 3,063 | 0.166% | 9.1 | 0.339 | 0.014 | 1.41 | 2.50 | 501 |
| Original, Gmsh 1.1 mm | 4,854 | 0.487% | 51.1 | 0.383 | 0.027 | 1.80 | 2.91 | 515 |

The release-selected pair passed all 36 repeat workers across all three orientations in STEP and IGES. On release IGES the native generation advantage saved 67 ms, while assembly and solve together cost 443 ms more. Gmsh finished the audited pipeline 1.15 s sooner. The independent STEP rotation passed with 0.230% native and 0.490% Gmsh energy error.

On the original specimen, tuning both routes again selected one native layer and 1.1 mm Gmsh. Both passed all 12 repeat workers. Original STEP matched the IGES free DOF counts and errors to the precision shown. The single native layer used 37% fewer DOFs than Gmsh here. Its 1.470% error on release IGES rules out applying the aligned result across load directions.

The [release screen and six-exchange repeats](2026-12-01-notch-layers.json) and [aligned screen and repeats](2026-12-01-notch-aligned.json) retain all 68 workers, including the six energy misses.

## Method

The benchmark patch overrides the axial count in the prism sweep. The cap constraints, in-plane refinement, tetrahedral split and cylinder projection use the production code. Each layer has the full cap triangulation. Removing one release IGES layer therefore saves 6,174 free DOFs. Gmsh 4.15.2 used Delaunay, seed 1 and curved Tet10 elevation. Each route used its default rim sampling. Selection minimized free DOFs among the tested settings that met both limits.

All exterior nodes receive the manufactured displacement (0.0001x³, 0, 0) mm about the CAD volume centroid. The body force is (−0.0018x, 0, 0) N/mm³, E is 2.5 MPa and ν is 0.25. Holding global x fixed makes the field invariant along an unrotated rail and varying along a rotated rail. Both routes used 125-point stiffness and load quadrature, diagonal-preconditioned CG with relative tolerance 1e-10 and absolute tolerance 1e-12, and a 343-point field-error integral normalized by independent integration over the analytic solid.

Each worker reconstructed the exact Tri6 exterior and shared midside node identities, checked face connectivity and labels through VTKHDF, and measured distance in both directions on each of the eight CAD faces. Distance is sampled. Assembly certified positive curved Jacobians with cubic Bernstein bounds and adaptive subdivision on final coordinates. The records include the minimum sampled determinant, integrated volume, distance refinements and error quadrature sensitivity.

## Replay

The release build used revision a81d1c51 plus [the benchmark patch](../../../demos/solver/cad_notch_layers.patch). Apply the patch in a scratch checkout, build the release Python extension there, and use that package in the curved notch study environment. Generate the independent exchange files with the [independent rotation instructions](../2026-12-01/sweep-rss/fine-notch.md). With one OpenBLAS and one OpenMP thread, run each command from the checkout in the shared queue.

```sh
qrun -l 'Directional notch' --progress report --interrupt restart --check-start 12 -- python demos/solver/cad_notch_layers.py "$HOLDOUT_FIXTURES" notch-layers.json
qrun -l 'Aligned notch' --progress report --interrupt restart --check-start 12 -- python demos/solver/cad_notch_layers.py "$HOLDOUT_FIXTURES" notch-aligned.json --aligned
```

Measured on an AMD Ryzen 7 7730U with 16 logical CPUs and 31,715,784 KiB usable RAM, Ubuntu 26.04.1 LTS x86_64, Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. Other fleet configurations are pending. This host has no outgoing job submission route.
