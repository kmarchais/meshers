# Linear tetrahedra on the notched prism

The lattice prism used 50,194 Tet4s on each of six notch imports. The locally sized Gmsh HXT mesh that passed the same bending tolerances on every import used 87,885–89,457. Across the six exchanges, Meshers generated the mesh in 75–78 ms and Gmsh took 368–523 ms. Each time is a median of three fresh workers on an AMD Ryzen 7 7730U.

![The release IGES notch meshed by Meshers and Gmsh, with the cumulative distributions of exterior triangle and tetrahedron shape. The dots mark the fifth percentiles.](2026-12-03-prism-tet4-quality.png)

Use `meshers.generate_cad(path, method="lattice-prism", order=1, size=0.39, chord_tolerance=0.0045)` to reproduce the Meshers setting. It seeds a triangular lattice inside the cap, leaves room for constrained triangulation along the CAD trims, and staggers neighboring columns through the solid. On planar walls, alternate rows reverse the diagonal direction. Local vertex relaxation checks each affected tetrahedron before moving a wall node.

## Shape and mesh size

The table covers the complete release IGES mesh. Each triangle or tetrahedron contributes one observation. The normalized MMG shapes are $4\sqrt{3}A / \sum_e |e|^2$ for a triangle and $72\sqrt{3}V / (\sum_e |e|^2)^{3/2}$ for a tetrahedron. A regular element scores one. P05 is the fifth percentile. The solver uses the four corner nodes and flat triangular faces throughout.

| Release IGES setting, mm | Exterior Tri3 | Tet4 | Nodes | Free DOFs | Triangle min / p05 / median | Tet4 min / p05 / median |
|---|---:|---:|---:|---:|---:|---:|
| Previous graded prism, 0.42 cap, 0.003 sag | 6,588 | 70,046 | 13,482 | 39,060 | .810 / .921 / .985 | .446 / .678 / .826 |
| Lattice prism, 0.39 cap, 0.0045 sag | 5,954 | 50,194 | 9,934 | 28,086 | .800 / .948 / .999 | .411 / .733 / .918 |
| Lattice prism, 0.30 cap, 0.0045 sag | 9,564 | 105,334 | 20,046 | 57,282 | .823 / .957 / .999 | .368 / .739 / .922 |
| Gmsh HXT, 0.30 bulk, 0.18 wall | 12,532 | 89,238 | 17,559 | 49,764 | .814 / .943 / .999 | .277 / .465 / .759 |
| Gmsh HXT, 0.22 uniform | 17,846 | 140,445 | 27,144 | 76,137 | .774 / .957 / 1.000 | .282 / .467 / .759 |

The 0.39 mm lattice prism improved both fifth percentiles over the previous graded prism and reduced the cell count by 28%. Its minimum triangle and minimum tetrahedron scores declined. The 0.30 mm lattice brought triangle p05 to 0.95656, close to the fine uniform Gmsh mesh at 0.95718.

## Bending accuracy and cost

The plate measures 12 × 8 × 4 mm and has a semicircular notch of radius 1.5 mm. The left end is clamped. A 3 mrad rotation prescribes displacement on the right end. Both routes use constant-strain linear tetrahedra with $E=1000$ MPa and $\nu=0$. Elastic energy and the thickness-weighted hoop stress on the notch wall must each agree with the independent curved-hexahedron reference within 2%, including its last refinement change. The geometry limits are 0.1% signed volume error and 0.01 mm sampled boundary distance in each direction. [Load and reference solution](notch-bending.md)

| Release IGES setting | Energy discrepancy | Wall-stress discrepancy | Generation ms | Assembly ms | Solve ms | Audited total s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| Previous graded prism, 0.42 | 1.817% | 1.458% | 75 | 462 | 477 | 1.22 | 781 |
| Lattice prism, 0.39 | 1.868% | 1.642% | 78 | 338 | 299 | 0.86 | 682 |
| Lattice prism, 0.30 | 1.124% | 1.399% | 116 | 655 | 766 | 1.84 | 956 |
| Gmsh HXT, 0.30/0.18 | 1.859% | 1.058% | 412 | 650 | 794 | 2.16 | 895 |
| Gmsh HXT, 0.22 uniform | 1.193% | 1.905% | 550 | 1,005 | 1,343 | 3.39 | 1,156 |

Peak memory is the worker high-water mark read after the solve. The generation clock covers CAD import, meshing, and extraction of the returned arrays with both bindings preloaded. The total includes reconstruction of the tagged tetrahedral exterior, VTKHDF skin readback, geometry and shape checks, assembly, Jacobi-preconditioned CG, and evaluation of the loaded plate. All eight CAD labels reached the solver. Each tetrahedron had positive signed volume. The 0.39 mm release IGES mesh measured 369.91551 mm³, with 0.0142% volume error and 0.00420 mm maximum sampled two-sided boundary distance.

Gmsh 4.15.2 used Frontal-Delaunay surfaces and optimized HXT or Delaunay tetrahedra. The local sizing field grows linearly from the notch wall to the bulk spacing over 3 mm. At 0.31/0.19 mm, HXT took 380 ms on release IGES but reached 2.00029% energy discrepancy on holdout STEP. The 0.22 mm uniform HXT mesh passed both release formats and missed wall stress on the other four imports. Delaunay at 0.32/0.19 mm passed the release screen and took 0.96–0.99 s to mesh. Reusing the coarse quadratic settings with actual Tet4s gave 42–53% energy discrepancy on release IGES.

All settings in the six-exchange repeat were selected on the release STEP and IGES files before testing the other two orientations. The 0.39 mm Meshers setting reached at most 1.871% energy discrepancy and 1.717% wall-stress discrepancy. The fastest Meshers generation among the repeated settings used 0.38 mm cap spacing and took 67–71 ms. The 0.39 mm setting used fewer cells and completed the audited pipeline sooner. [Screen results, all repeat workers, and per-face distributions](2026-12-03-prism-tet4-quality.json)

## Comparison at similar element counts

On release IGES, uniform 0.31 mm Gmsh HXT produced 51,552 Tet4s, within 2.8% of the 0.39 mm lattice prism's 50,194. Surface triangle p05 was 0.9465 versus 0.9480 for Meshers. Tet4 p05 was 0.4670 versus 0.7331. Gmsh had the better surface minimum, 0.833 versus 0.800. At this count its energy discrepancy reached 2.293% and wall-stress discrepancy reached 3.429%.

At the fine end, a 0.28 mm lattice prism used 131,434 Tet4s against 140,445 for uniform 0.22 mm HXT. Both met both error limits on release IGES. Exterior triangle p05 was nearly tied at 0.95774 for Meshers and 0.95718 for Gmsh. Meshers had the higher surface minimum (0.831 versus 0.774) and tetrahedron p05 (0.742 versus 0.467). Gmsh had the higher triangle median (0.99992 versus 0.99905). Median generation took 118 ms for Meshers and 530 ms for Gmsh. Audited totals were 2.33 s and 3.47 s. The separate 0.275 mm lattice trial came within 3.3% of Gmsh's element count and gave triangle p05 of 0.95720.

On independent STEP and IGES, the 0.28 mm lattice prism scored 0.958–0.959 for exterior triangle p05 and 0.742 for Tet4 p05. Uniform HXT scored 0.956–0.957 and 0.463–0.465. Meshers passed both bending checks. Gmsh's wall-stress discrepancies were 2.08% and 2.07%. Each final-build holdout replay ran once. On overlapping settings, the final build reproduced the previous exterior and volume quality distributions, element counts, free DOFs, and energy and stress results.

A follow-up Fedoo study measures the raw bending stress near the curved rim and straight edges across five refinement levels. [Local stress convergence](notch-fedoo-edges.md)

## Independent geometries

Moving the notch into the plate gives a complete bore. At the same requested 0.39 mm spacing and 0.0045 mm rim sag, Meshers used 50,322 tetrahedra and gave a triangle p05 of 0.943 in both formats. Gmsh HXT used 28,359–28,502 and scored 0.935. Meshers reached a sampled two-sided boundary error of 0.00440 mm. Gmsh reached 0.01033–0.01039 mm against the 0.01 mm limit.

A second holdout used a straight tube with two cylindrical walls. At the same requested spacing, Gmsh gave better exterior triangles (p05 0.928–0.929 versus 0.862), while Meshers gave better volume tetrahedra (p05 0.731 versus 0.452–0.454). The tube carries 1 MPa internal pressure with its caps constrained axially, $E=1000$ MPa and $\nu=0.25$. The Lamé solution gives 0.521308 mm³ bore expansion. Meshers used 32,919 Tet4s and reached 0.849% relative expansion error. Gmsh used 16,203–16,238 and reached 1.319–1.330% against the 1% response target.

At 0.32 mm, Gmsh passed the plate geometry check with 47,837 cells. On both tube formats it passed the pressure check with 26,798 cells, 0.978% expansion error and triangle p05 of 0.926. Meshers still had the higher tube Tet4 p05, 0.731 versus 0.468. Meshing plus the pressure solve took 0.68–0.71 s for Meshers and 0.78–0.79 s for Gmsh. These are one-worker transfer checks. Each of the 16 meshes had one connected component, positive signed cell volumes, matching exterior connectivity and winding, and the expected CAD face labels. [Through-bore and tube measurements](2026-12-03-prism-tet4-holdouts.json)

## Replay

The measurements cover one AMD Ryzen 7 7730U with 16 logical CPUs, 30.25 GiB usable RAM and Linux x86-64. The Dell G3, Lenovo, MacBook and OMEN configurations remain unmeasured. Install the release extension and the CAD and solver dependencies from the bending study. Set `HOLDOUT_FIXTURES` to the directory containing the independent rotation. [Fixture generation parameters](../2026-12-01/sweep-rss/fine-notch.md#replay)

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
qrun -l 'Notch Tet4 finalists' --progress report --interrupt restart --check-start 5 -- python demos/solver/cad_prism_surface_quality.py "$HOLDOUT_FIXTURES" comparison.json --tet4 --settings 33 37 32 39 28 20 11
qrun -l 'Notch Tet4 count comparison' --progress report --interrupt restart --check-start 5 -- python demos/solver/cad_prism_surface_quality.py "$HOLDOUT_FIXTURES" counts.json --tet4 --shapes release --formats iges --settings 33 20 40 39 42 41
qrun -l 'Fine Tet4 holdout' --progress report --interrupt restart --check-start 5 -- python demos/solver/cad_prism_surface_quality.py "$HOLDOUT_FIXTURES" holdout.json --tet4 --shapes holdout --repeats 1 --settings 33 20 41 39
qrun -l 'Tube and plate Tet4 transfer' --progress report --interrupt restart --check-start 5 -- python -m tools.cad_benchmark --case plate tube --format step iges --route meshers-lattice-prism gmsh-hxt --size 0.39 --chord-tolerance-mm 0.0045 --distance-mm 0.01 --relative-volume-error 0.001 --tube-fea --output transfer.json
```

For the additional Gmsh transfer settings, use `--route gmsh-hxt --size 0.32 0.28` with the same geometry and pressure checks. The notch archive retains 228 solves, including all 52 tolerance misses, and 65 geometry-only spacing trials. Each study records its settings and extension fingerprint. The early lattice trials used separate experimental builds of the graded method. The `final-repeats`, `matched`, and `replay` studies use the public `lattice-prism` option.
