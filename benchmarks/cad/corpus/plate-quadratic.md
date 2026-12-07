# Quadratic plate with an offset through-hole

The 12 × 8 × 4 mm plate has a 1.5 mm radius bore at (4, 3) mm. Both routes read the pinned STEP and IGES files from the CAD fixtures. The Meshers prism route uses its default circular chord spacing. Gmsh 4.15.2 uses Delaunay tetrahedra and second-order elevation. Import-time fixes, sewing and solid creation are disabled. The additional sewn IGES control explicitly calls OCC healing at 1e-7 mm with sewing and solid creation enabled and all three defect fixes disabled. Its generation time includes repair.

Uniform axial extension tests cap labels and the area removed by the bore. The bottom cap is clamped, the top cap moves 0.004 mm in the axial direction with free lateral motion, and the lateral walls are traction-free. With Young's modulus 1000 MPa and Poisson's ratio zero, the exact axial strain is 0.001 and the cap reaction is (96 − 2.25π) N. The Tet10 elasticity assembly uses a 14-point volume rule and SciPy's sparse direct solver. This affine solution isolates geometry and boundary-condition errors. It does not exercise a stress concentration.

Each run must pass whole-cell Jacobian certification and Tri6 exterior reconstruction, match the seven original face labels, stay within 0.01 mm in both sampled boundary directions, and meet 0.1% relative error in signed volume and cap reaction. The forward audit uses a six-subdivision barycentric grid on each Tri6. Reverse probes use 37 angular samples at seven bore heights, a 9 × 9 grid on each planar rectangle, and 37 rim points on each perforated cap.

The table compares the fastest accepted STEP setting of the two spacings tried (1 and 2 mm). Times are single observations on a Ryzen 7 7730U. Generation includes reading the exchange file. Assembly includes independent mapping checks. The snapshot reports each worker's peak resident memory and both directions of sampled distance by face.

| Route at 2 mm | Free DOFs | Reaction error | Generation | Assembly | Solve |
| --- | ---: | ---: | ---: | ---: | ---: |
| Meshers prism | 4752 | 0.0000776% | 8.7 ms | 74.3 ms | 85.7 ms |
| Gmsh | 2061 | 0.00541% | 25.5 ms | 28.0 ms | 31.4 ms |

The prism produced the smaller bore error. Gmsh used fewer degrees of freedom and finished generation, assembly and solve sooner at the common acceptance thresholds. All ten settings passed, including raw and explicitly sewn IGES. The four other hardware configurations remain pending. [Configuration and measurements](2026-12-01-plate-quadratic.json)

Run the plate study with the release binding and the CAD and solver benchmark dependencies. Supply the repository root, solver demo directory, and queue progress module on the Python path. Set OpenBLAS, MKL, OpenMP and Rayon to one thread. Queue the following command through the shared compute queue.

```sh
python demos/solver/cad_plate_quadratic.py benchmarks/cad/corpus/2026-12-01-plate-quadratic.json
```

## Transverse tension at the bore

On the same plate, prescribe (uₓ, uᵧ) = (0, 0) on x = 0 and (0.012, 0) mm on x = 12 mm. Set u_z = 0 on the bottom cap. All other displacement components have natural zero-traction conditions, including both components of in-plane traction on the bore. The homogeneous material has E = 1000 MPa and ν = 0. Both 3D routes use the same isoparametric Tet10 assembly, 14-point volume rule, sparse direct solver and CAD audits as the axial test.

Measure circumferential stress averaged over the bore wall with angular weight sin²θ, where θ is measured from the x axis. This emphasizes the upper and lower ligaments under x tension. The observable measures the concentration over a finite region. A pointwise peak would require a separate convergence study.

With ν = 0 the hoop stress equals E times hoop strain. On the exact circle, the hoop strain is (uᵣ + ∂uθ/∂θ)/R. Integrating the derivative by parts gives a displacement-only observable. Integrate E(uᵣ sin²θ − 2uθ sinθ cosθ)/R on the wall and divide by πR times the thickness. The 3D evaluation uses radial projections at six quadrature points per labelled Tri6 face and the curved face area. Its displacement trace and its approximation of the cylindrical wall both contribute to error.

### Independent reference

The extrusion, in-plane end conditions and zero Poisson ratio admit a z-independent solution with u_z = 0 throughout. This field satisfies the full 3D equilibrium and face conditions. A separate plane elasticity implementation uses constant-strain triangles, analytic element stiffness and the actual offset rectangle and hole. Each of the four rectangle edges is split into n intervals. The reference mesh joins these points to their radial projections on the circle with n radial layers, splits each quadrilateral and represents the bore by chords. Periodic angular trapezoidal integration on the bore nodes converges along with the linear displacement field. The independent solver constructs its mesh directly from the plate dimensions.

Use the finest reference directly. Add the entire last relative refinement change to each measured relative error as an empirical allowance. Acceptance requires this sum to stay within 2%, both sampled geometry distances within 0.01 mm, and signed volume within 0.1%. The last reference change must also be below 0.2% and less than half the preceding change. The allowance estimates reference discretization error empirically.

The snapshot includes every spacing, raw IGES and the explicitly sewn control, sampled distances by label, signed volume, cell mapping metrics, node and cell counts, free DOFs, generation, assembly, sparse solve, worker peak RSS and elapsed time including process startup and audits. Times are single observations. On other hardware, the OMEN link allowed read access only and the inventory supplied no SSH route to the Lenovo, G3 or MacBook. Their measurements are pending.

Replay under the same queue and environment as the axial test.

```sh
python demos/solver/cad_plate_bore.py benchmarks/cad/corpus/2026-12-01-plate-bore.json
```

### Matched 2% stress tolerance

The five reference values were 1.712676, 1.749554, 1.760700, 1.763672, 1.764429 MPa. The finest mesh used 148,224 nodes. Its last change contributed 0.043% to the error budget. The nominal stress of an unperforated plate under the prescribed extension is 1 MPa.

The table gives the fastest accepted setting by full elapsed time among the tested spacings on the Ryzen 7 7730U. Generation includes the exchange import. Assembly includes the cell mapping audit. Wall time also includes worker startup, label and geometry checks, and stress evaluation.

| Format | Route | Size (mm) | Free DOFs | Stress error | Generation (s) | Assembly (s) | Solve (s) | Wall (s) | Peak RSS (MiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| STEP | Meshers prism | 2 | 5,868 | 0.261% | 0.010 | 0.069 | 0.149 | 1.26 | 463 |
| STEP | Gmsh | 0.8 | 17,913 | 1.057% | 0.102 | 0.211 | 2.847 | 4.20 | 718 |
| IGES | Meshers prism | 2 | 5,868 | 0.261% | 0.008 | 0.070 | 0.149 | 1.27 | 463 |
| IGES | Gmsh | 0.8 | 17,913 | 1.057% | 0.096 | 0.210 | 2.862 | 4.19 | 705 |
| IGES | Gmsh sewn | 0.8 | 17,913 | 1.057% | 0.094 | 0.200 | 2.878 | 4.20 | 717 |

All 21 meshes passed the geometry and label checks. Twelve met the stress tolerance. The nine misses were Gmsh at 2, 1.4 and 1 mm across the three import variants. Refining Gmsh to 0.8 mm met the target in each variant. This comparison covers the default prism bore spacing and uniform Gmsh sizing. Local Gmsh refinement and other stress observables could change the ordering. [All reference levels and 3D runs](2026-12-01-plate-bore.json)

### Local bore refinement

The local study repeats the transverse load, independent reference and acceptance tests above. Gmsh 4.15.2 sets the target size on the bore to 0.5, 0.75 or 1 mm. Its size callback increases that target linearly with radial distance from the bore wall, reaching the bulk size one bore radius (1.5 mm) from the wall. Meshers sets the maximum chord sag when sampling the circular profile to 0.008, 0.025 or 0.075 mm before generating the quadratic mesh. Both routes use bulk sizes of 2 and 3 mm. The Gmsh wall size and the Meshers sag control different lengths.

Each setting runs three times per format in fresh workers. Uniform Gmsh at 0.8 mm and the default Meshers chord setting at 2 mm also run three times as controls. Both routes import the pinned STEP and IGES fixtures directly with the same end displacements as above. Gmsh healing and sewing are disabled. The ranking requires all three runs to pass and uses median elapsed time from worker launch through exit, including geometry checks. Stage times and peak worker RSS are medians of the same three runs. Thread limits and package versions appear in the snapshot.

Replay with the environment used for the transverse test.

```sh
python demos/solver/cad_plate_bore.py --local-refinement benchmarks/cad/corpus/2026-12-01-plate-bore-local.json
```

Both formats reached their fastest passing median at a bulk size of 3 mm. Gmsh used a 0.75 mm bore size and Meshers used 0.025 mm chord sag. The table includes the 0.0429% reference allowance in the stress error.

| Format | Route | Cells | Nodes | Free DOFs | Stress error + allowance | Generation (s) | Assembly (s) | Solve (s) | Wall (s) | Peak RSS (MiB) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| STEP | Meshers prism | 612 | 1,180 | 3,164 | 1.293% | 0.008 | 0.038 | 0.053 | 1.109 | 438 |
| STEP | Gmsh | 767 | 1,461 | 4,038 | 1.886% | 0.036 | 0.046 | 0.131 | 1.222 | 471 |
| IGES | Meshers prism | 612 | 1,180 | 3,164 | 1.293% | 0.008 | 0.039 | 0.051 | 1.093 | 436 |
| IGES | Gmsh | 767 | 1,461 | 4,038 | 1.886% | 0.035 | 0.048 | 0.130 | 1.199 | 469 |

Local sizing reduced Gmsh wall time from 4.151 to 1.222 s on STEP and from 4.152 to 1.199 s on IGES. The Meshers controls took 1.219 and 1.211 s. With both routes tuned, Meshers finished about 0.11 s sooner in each format. These comparisons cover the tested settings on the Ryzen 7 7730U. Other machines remain pending because this host has no configured submission route to them.

All 84 runs completed with seven CAD face labels, matching exterior connectivity and positive sampled cell Jacobians. Across the sweep, the largest sampled mesh-to-CAD and reverse distances were 0.000810 and 0.000619 mm (rounded upward). The largest relative volume error was 0.00256%. Sixty runs passed. All 24 misses exceeded the stress tolerance at a Gmsh bore size of 1 mm or a Meshers chord sag of 0.075 mm, at both bulk sizes and in both formats. The snapshot retains each repeat, including per-label triangle counts, sampled distances, volume and Jacobian metrics. [Reference and all 84 runs](2026-12-01-plate-bore-local.json)
