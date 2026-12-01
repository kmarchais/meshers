# Cubic cap settings under finite-plate notch tension

Both native cap settings selected on manufactured cubic energy met the 2% weighted hoop-stress target on all six exchanges. The earlier stress-selected native control also passed all six and used 2,184 free displacement DOFs. It reproduced the original STEP control at 1.8010202804 MPa. The Gmsh control selected on the original plate (3 mm bulk, 1 mm wall) missed on release STEP, release IGES and independent-rotation STEP.

## Fixed settings

Each row spans original, release rotation and independent rotation, each in STEP and solid B-rep IGES. Error includes the reference allowance. Pipeline times span the six three-worker medians. Gmsh size pairs give bulk/wall spacing.

| Setting | Passing workers | Error + allowance (%) | Free DOFs | Pipeline (s) |
|---|---:|---:|---:|---:|
| Native 1.125 mm, 3 layers | 18/18 | 0.167–0.205 | 11784–12484 | 0.938–1.209 |
| Native 1.3 mm, 1 layer | 18/18 | 0.160–0.186 | 3900–3956 | 0.269–0.277 |
| Native 3 mm, 0.025 mm sag | 18/18 | 0.580–0.580 | 2184–2184 | 0.223–0.244 |
| Gmsh 3/1 mm | 9/18 | 1.902–2.210 | 2257–2278 | 0.287–0.294 |
| Gmsh 3/0.75 mm | 18/18 | 0.898–1.069 | 3666–3759 | 0.356–0.389 |
| Gmsh 2/1 mm | 18/18 | 1.338–1.535 | 3142–3214 | 0.320–0.336 |
| Gmsh uniform 0.98 mm | 18/18 | 1.293–1.385 | 11730–12054 | 1.173–1.687 |
| Gmsh uniform 1.1 mm | 18/18 | 1.327–1.549 | 8756–8843 | 0.824–0.919 |
| Gmsh uniform 1.11 mm | 18/18 | 1.325–1.467 | 8726–8789 | 0.766–1.090 |

## Fastest passing setting measured

For each route and exchange, minimize median audited pipeline time among settings passing all three workers. The clock starts before reading CAD supports and ends after the face audit, VTKHDF skin round-trip, assembly, sparse direct solve and stress integral. It excludes Python startup. Each stage and peak RSS below is the median for the selected setting.

| Exchange | Setting | Cells / nodes / free DOFs | Stress (MPa) | Generate / assemble / solve (ms) | Pipeline (s) | Peak RSS (MiB) |
|---|---|---:|---:|---:|---:|---:|
| Original STEP | Native 3 mm, 0.025 mm sag | 426 / 830 / 2184 | 1.801020 | 9.0 / 26.2 / 22.9 | 0.227 | 446 |
| Original STEP | Gmsh 3/1 mm | 415 / 862 / 2278 | 1.777084 | 67.3 / 25.6 / 29.0 | 0.294 | 465 |
| Original IGES | Native 3 mm, 0.025 mm sag | 426 / 830 / 2184 | 1.801020 | 7.9 / 26.3 / 22.7 | 0.223 | 445 |
| Original IGES | Gmsh 3/1 mm | 415 / 862 / 2278 | 1.777084 | 64.7 / 25.4 / 28.4 | 0.287 | 463 |
| Release STEP | Native 3 mm, 0.025 mm sag | 426 / 830 / 2184 | 1.801020 | 8.7 / 26.2 / 22.3 | 0.229 | 445 |
| Release STEP | Gmsh 2/1 mm | 611 / 1213 / 3199 | 1.786629 | 65.9 / 38.5 / 58.0 | 0.334 | 474 |
| Release IGES | Native 3 mm, 0.025 mm sag | 426 / 830 / 2184 | 1.801020 | 8.6 / 26.5 / 22.8 | 0.229 | 445 |
| Release IGES | Gmsh 2/1 mm | 596 / 1194 / 3142 | 1.787312 | 63.1 / 36.6 / 61.0 | 0.334 | 473 |
| Holdout STEP | Native 3 mm, 0.025 mm sag | 426 / 830 / 2184 | 1.801020 | 9.8 / 26.6 / 22.7 | 0.244 | 446 |
| Holdout STEP | Gmsh 2/1 mm | 614 / 1216 / 3208 | 1.785546 | 65.0 / 38.3 / 57.8 | 0.335 | 472 |
| Holdout IGES | Native 3 mm, 0.025 mm sag | 426 / 830 / 2184 | 1.801020 | 7.9 / 26.9 / 23.0 | 0.228 | 446 |
| Holdout IGES | Gmsh 3/1 mm | 415 / 862 / 2278 | 1.777102 | 65.9 / 26.1 / 28.8 | 0.292 | 463 |

## Load, geometry and limits

The reference is the existing five-level plane-triangle solution, 1.810064112 MPa on the finest grid. Its last relative change, 0.08054%, consumes part of the 2% error budget. The observable averages hoop stress through the thickness with sin²θ weighting on the semicylinder. The reference reduction applies because E = 1000 MPa, ν = 0 and the in-plane extension is uniform through the thickness. A single native layer can therefore resolve the axial dependence here. These measurements do not establish peak notch stress or accuracy for bending or nonzero Poisson ratio.

Workers mesh each exchange in its imported orientation, then apply the inverse fixture rotation to coordinates and CAD supports before assembly. At local x = 0 and 12 mm the labelled end nodes receive (uₓ, uᵧ) = (0, 0) and (0.012, 0) mm. Local u_z is fixed on the bottom cap. Remaining components are free. The local Gmsh field grows linearly from wall size to bulk size over 1.5 mm radial distance. Direct OCC import uses Delaunay, seed 1 and curved Tet10 elevation. Assembly uses the 14-point stiffness rule.

All 162 workers finished. Each reconstructed the conforming Tri6 exterior, compared its connectivity and eight tags against the VTKHDF reader, and supplied those read-back arrays to the load and stress routines. Whole-cell Jacobian bounds passed. Maximum sampled forward and reverse face distances were 0.000841 and 0.000545 mm (limit 0.01 mm). The largest relative volume error was 0.000687% (limit 0.1%). The face test reuses the original notch study's six-subdivision Tri6 sampling and trimmed-face reverse witnesses. All 9 misses exceeded the stress budget.

The ranking covers nine settings and three fresh workers per exchange on one Ryzen 7 7730U with 16 logical CPUs and 32,476,962,816 bytes of RAM, running Ubuntu 26.04.1 x86_64. Close timings may change order on a repeat. Other fleet configurations are pending because this host has no outgoing submission route. The record includes individual stage costs, worker peak RSS, input and binary hashes, hardware, software versions and thread settings. [Worker records](2026-12-01-notch-transfer.json)

## Replay

Use the patched binding from the [cap study](notch-cap-spacing.md), the [independent rotation fixture](../2026-12-01/sweep-rss/fine-notch.md) and the [weighted stress reference](../corpus/notch-quadratic.md). Set the numerical thread counts to one as in the measurement record. From the repository root, with the CAD solver and queue dependencies on the Python path, run

```bash
qrun -l 'Notch stress transfer' --progress report --interrupt restart --check-start 12 -- python demos/solver/cad_notch_transfer.py "$HOLDOUT_FIXTURES" benchmarks/cad/partition/2026-12-01-notch-transfer.json
```
