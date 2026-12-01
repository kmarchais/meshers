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
