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
