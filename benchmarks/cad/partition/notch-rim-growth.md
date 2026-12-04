# Local Tet4 refinement for bending stress at a notch

Meshers reached the same local stress targets as wall-refined Gmsh HXT in all six STEP and IGES imports of the notched plate. On release IGES it needed 190,055 tetrahedra and 3.82 s through Fedoo and the geometry audit. The previous lattice took 10.94 s with 444,368 tetrahedra, and Gmsh took 13.20 s with 355,917. Each time is the median of three fresh workers. [Worker records and settings](2026-12-03-notch-rim-growth.json)

The follow-up measures generation, solve time, stress error and MMG quality with element counts matched within 4%. [Matched-count study](notch-matched-count.md)

```python
mesh = meshers.generate_cad(
    path,
    method="lattice-prism",
    order=1,
    size=0.39,
    chord_tolerance=0.0006,
    rim_growth=0.24,
)
```

## Cost at the same stress accuracy

The tight target allows 10% relative RMS stress error in the curved rim band and 15% along the two vertical notch edges. The wider target allows 15% and 20%. Both require the same geometry, energy and equilibrium checks. Thirteen settings selected on release IGES ran on all six imports. Within each route and target, the table uses the passing setting with the lowest geometric mean pipeline time across the six imports. Five of the six imports rejected the previous lattice’s faster candidate at the wider target.

| Rim / edge limits | Route | Sizing | Tet4 range over six | Worst rim / edge errors | Release IGES / independent STEP, s |
|---|---:|---:|---:|---:|---:|
| 10% / 15% | Meshers with rim growth | 0.39 / 0.0006 / 0.24 | 190,055–198,779 | 9.67% / 13.24% | 3.82 / 3.96 |
| 10% / 15% | Previous lattice | 0.39 / 0.00006 | 418,708–459,304 | 9.93% / 13.94% | 10.94 / 11.43 |
| 10% / 15% | Gmsh HXT | 0.31 / 0.04 / 1.4 | 355,917–362,561 | 9.91% / 14.52% | 13.20 / 13.50 |
| 15% / 20% | Meshers with rim growth | 0.39 / 0.00095 / 0.38 | 81,843–84,524 | 14.87% / 19.67% | 1.57 / 1.50 |
| 15% / 20% | Previous lattice | 0.39 / 0.00024 | 130,010–131,315 | 13.85% / 19.73% | 2.63 / 2.71 |
| 15% / 20% | Gmsh HXT | 0.31 / 0.07 / 1.5 | 182,258–183,657 | 13.60% / 19.81% | 5.61 / 5.76 |

Meshers sizing gives cap spacing and chord tolerance in millimetres, followed by dimensionless growth where enabled. Gmsh sizing gives bulk spacing, wall spacing and transition distance in millimetres. Times above use three runs per setting on release IGES and independent STEP. Tight finalists ran three times on all six imports. The second and third runs used opposite route orders. Every repeated mesh reproduced the point, Tet4, exterior-triangle and tag arrays byte for byte.

| Tight target, median seconds | Meshers with rim growth | Previous lattice | Gmsh HXT | Gmsh time / new Meshers time |
|---|---:|---:|---:|---:|
| Release rotation IGES | 3.82 | 10.94 | 13.20 | 3.46× |
| Independent rotation STEP | 3.96 | 11.43 | 13.50 | 3.41× |
| Original IGES | 3.96 | 10.12 | 12.91 | 3.26× |
| Release rotation STEP | 3.89 | 10.15 | 13.55 | 3.48× |
| Independent rotation IGES | 3.94 | 10.17 | 13.00 | 3.30× |
| Original STEP | 3.85 | 10.06 | 12.93 | 3.36× |

| Tight target, release IGES | Free DOFs | Generate s | Assemble s | Solve s | Generate + assemble + solve s | Peak MiB | CG iterations |
|---|---:|---:|---:|---:|---:|---:|---:|
| Meshers with rim growth | 104,046 | 0.159 | 0.749 | 2.059 | 2.993 | 1046 | 619 |
| Previous lattice | 265,500 | 0.487 | 1.757 | 6.662 | 8.883 | 1799 | 763 |
| Gmsh HXT | 203,349 | 2.327 | 1.870 | 7.080 | 11.275 | 1573 | 825 |

## Shape of the cells at the notch

![Identical specimen-coordinate windows in the upper cap of the notched plate for the previous lattice, local rim grading, and Gmsh HXT.](2026-12-03-notch-rim-meshes.png)

| Release IGES | Tet4 min | Tet4 p05 | Tet4 median | Edge Tri3 min | Edge Tri3 p05 | Edge Tri3 median | Whole-solid stress error |
|---|---:|---:|---:|---:|---:|---:|---:|
| Meshers with rim growth | 0.390 | 0.710 | 0.863 | 0.834 | 0.863 | 0.972 | 13.07% |
| Previous lattice | 0.336 | 0.706 | 0.849 | 0.807 | 0.863 | 0.974 | 13.11% |
| Gmsh HXT | 0.278 | 0.462 | 0.753 | 0.803 | 0.943 | 0.996 | 13.37% |

A regular Tet4 and an equilateral Tri3 each have normalized MMG quality 1. Here p05 is the fifth percentile. The triangle columns cover exterior triangles touching a labelled CAD edge. Gmsh had the higher edge-triangle p05, while the Meshers lattice had the higher volume-cell p05. Whole-solid stress error remained around 13% on these meshes. The 10% criterion applies to the rim band.

At the notch itself, the two curved rims consist of vertices shared by the tagged cylinder and either cap. Among the 735 Meshers tetrahedra touching these vertices, Tet4 p05 was 0.599. For the 776 corresponding Gmsh tetrahedra it was 0.635. The exterior Tri3 scores were 0.863 and 0.940. The earlier lattice scored 0.611 and 0.863. Local MMG quality slightly favored the previous lattice over the new one and favored Gmsh over both. The time saving at the stress target came from putting fewer cells into the solve. All four solver-input array hashes matched when regenerating each mesh for the figure.

## Convergence

The five-level series uses bulk sizes of 0.60, 0.48, 0.39, 0.30 and 0.24 mm, fixed growth of 0.24, and chord tolerance proportional to bulk spacing squared. Each reported order is the slope of log(error) against log((volume / Tet4 count)^(1/3)) over the three finest meshes. The scalar strain-energy error and the tensor stress RMS use different norms.

| Import | Energy | Displacement | Whole-solid stress | Rim stress | Vertical-edge stress |
|---|---:|---:|---:|---:|---:|
| Release IGES | 2.72 | 2.59 | 1.33 | 0.70 | 0.69 |
| Independent STEP | 2.90 | 2.83 | 1.46 | 0.66 | 0.67 |

On release IGES, tightening the bulk spacing from 0.39 to 0.24 mm reduced rim stress error from 9.67% to 7.70% and vertical-edge error from 13.23% to 10.59%. The count rose from 190,055 to 503,519 cells. Independent STEP gave 7.61% and 10.82% at the finest spacing. The 0.60 and 0.48 mm settings exceeded the 2% energy limit on both imports. The fitted rates describe this locally graded series and its changing distribution of edge lengths.

## Independent pressure test

A thick cylinder with a 3 mm inner radius, 5 mm outer radius and 4 mm height has an analytic plane-strain Lamé solution. A 1 MPa pressure acts on the bore. Both caps enforce zero axial displacement and slide in-plane. Three scalar constraints remove rigid in-plane motion. Young’s modulus is 1,000 MPa and Poisson’s ratio is 0.25. Independent Tet4 stiffness assembly gives displacements and raw stress tensors for comparison at 4,096 common points across the wall and 4,096 near the bore rims. The exact strain energy is 0.260654 N·mm.

At 0.6 mm bulk spacing and 0.0045 mm chord tolerance, enabling growth of 0.25 cut bore-rim error from 12.38% to 8.95% and increased the count from 13,438 to 41,375 Tet4s. The table gives the fastest tested setting for each route that meets both 10% stress limits, the 1% expansion and energy limits, and the same geometry tolerances. The initial 18 trials included six misses on pressure or geometry. Four finer Gmsh trials followed when the original uniform 0.32 mm control gave 11.49% rim stress error. Each tube setting ran once per exchange. All 22 runs located every stress probe. The maximum difference between twice the computed strain energy and the external pressure work was 2.0e−15 N·mm.

| Tube route | STEP / IGES Tet4s | STEP solid stress | STEP rim stress | STEP expansion error | Audited s, STEP / IGES |
|---|---:|---:|---:|---:|---:|
| Previous lattice | 31,088 / 31,088 | 8.88% | 8.23% | 0.717% | 0.906 / 0.903 |
| Meshers with rim growth | 41,375 / 41,375 | 7.60% | 8.95% | 0.685% | 1.131 / 1.153 |
| Gmsh HXT | 43,258 / 43,257 | 8.35% | 9.73% | 0.707% | 1.674 / 1.644 |

The previous lattice used 0.8 mm spacing and a tighter 0.002 mm chord tolerance. It reached the joint target in less time than the growth setting. This pressure solution varies radially and is constant through the thickness. The change remains opt-in for problems where stresses near circular features govern the mesh.

## What changed in the mesh

A tighter chord tolerance brings the mesh closer to the curved wall. The bending stress is measured in material up to 0.4 mm from the rim. The new `rim_growth` option starts with the actual chord lengths. At distance `d` from a chord, a chord of length `c` requests cap spacing `c + rim_growth * d`. The bulk spacing caps this value. The mesher inserts centroids into oversized cap triangles inside the material, retriangulates with the boundary constraints in place, then smooths the cap and sweeps it. The existing column algorithm uses local cap edge lengths to set the heights of the tetrahedra. Smaller growth extends the fine region farther from the wall. The option applies to the Tet4 lattice prism with planar or cylindrical walls.

At the same 0.39 mm bulk spacing and 0.001125 mm chord tolerance on release IGES, enabling growth of 0.25 increased the mesh from 63,837 to 113,570 tetrahedra. Rim stress error fell from 19.65% to 12.09% and vertical-edge error from 28.68% to 17.88% against the level-17 reference. The audited solve took 2.11 s, up from 1.14 s. At fixed error the extra resolution near the wall lets Meshers use a coarser rim than the previous lattice.

Two alternatives used the same field. Splitting each triangle’s longest edge when unconstrained, and using the centroid otherwise, missed the tight stress target in nine of eleven trials. Removing axial intervals away from the caps reduced the lower-tail Tet4 shape score. On the release screens, the centroid rule gave the better cost at the tight stress target. [Edge-bisection patch](rim-growth-trials/edge-bisection.patch) · [Axial-grading patch](rim-growth-trials/axial-grading.patch)

## Problem and acceptance criteria

The notched solid is 12 × 8 × 4 mm with a semicircular cutout of radius 1.5 mm. The three placements are the original plate, the release rotation and an independent rotation of the same plate. Each has a STEP and an IGES export. Fedoo assembles isotropic small-strain Tet4 elasticity with Young's modulus 1,000 MPa and Poisson's ratio zero. The end at x = 0 is clamped. The end at x = 12 has displacement (0.003(z − 2), 0, 0) mm in specimen coordinates. The remaining faces are free. All routes use the same diagonally preconditioned CG solver and relative tolerance of 1e−10.

The stress error is the relative RMS difference of the full unsmoothed stress tensor at common material points. There are 4,006 probes within 0.4 mm of the curved cap rims, 4,059 around the two vertical edges at the ends of the semicircle, 4,096 by the far straight cap edge, and 3,943 across the solid. Fedoo's Gauss-point stresses are checked against the gradients of its solved displacements. The exact region definitions and integration rules are in the [original field study](notch-fedoo-edges.md).

Both local stress limits must pass on each import. Every accepted notch mesh must also meet 2% strain-energy error, 0.1% signed-volume error and 0.01 mm sampled two-sided boundary distance. The checks reconstruct the Tet4 exterior, verify positive signed cell volumes, recover all eight face labels and 18 distinct adjacent face pairs from the VTKHDF skin, and audit the free-equation residual. Across the six tight Meshers meshes, the largest sampled distance was 0.0005901 mm, and the maximum relative volume error was 0.00201%. The audited time starts at CAD support extraction and includes meshing, skin readback, assembly, CG, geometry checks and stress sampling. Generation includes CAD import and extraction with both libraries preloaded. Worker startup is outside these clocks. Peak RSS is the process high-water mark sampled after the solve and stress interpolation.

The reference uses independent scikit-fem Q2 hexahedra on the curved notch. The finest mesh had 376,809 displacement DOFs, took 300 s, and gave 0.05284283 N·mm strain energy. Refining from level 17 to 21 changed the reference stress field by 0.48% across the solid, 2.27% at the curved rims, 0.27% at the straight edge and 2.98% at the vertical edges. The selected tight Meshers setting also passes on all six imports when scored against level 17. With that coarser reference, the previous lattice exceeds the tight target on four imports and Gmsh on two. The largest change in either reported local stress error for a tight finalist is 0.23 percentage points. The wider Meshers setting exceeds its target on two imports at level 17. These changes measure reference sensitivity. Pointwise peak stress remains outside this comparison.

## Replay

The archive includes 227 notch workers and 22 tube workers, including tolerance misses. It records each worker's parameters, fixture digest, stage times, geometry, shape and field errors. The earlier exploratory phases use reference levels 13 and 17. Confirmation, transfer, repeats and the convergence series use levels 17 and 21. For the discarded algorithms, apply the corresponding patch to this revision in a separate checkout and rebuild the extension before replaying its phase.

Build Meshers in release mode with the local rim-sizing implementation from `69c7d099` and use the benchmark scripts from this report’s revision. Install the CAD and VTK dependencies, Fedoo 1.0.0b2, Simcoon 2.6.0, scikit-fem 12.0.2 and Gmsh 4.15.2. The notch Gmsh runs use HXT, seed 1, one thread and a background size field that grows linearly from the cylindrical wall over the specified transition distance. OCC import repair is disabled on both notch formats. Prepare the [independently rotated STEP and IGES fixtures](../2026-12-01/sweep-rss/fine-notch.md#replay) and set the variables below to the fixture and reference-cache directories. Run from the repository root.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
archive=benchmarks/cad/partition/2026-12-03-notch-rim-growth.json
qrun -l 'Notch Q2 reference fields' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_notch_fedoo.py reference "$FIELD_CACHE" --levels 13 17 21
qrun -l 'Repeat notch stress measurements' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_notch_rim_sizing.py "$archive" "$FIELD_CACHE" "$HOLDOUT_FIXTURES" repeats.json --phase repeats
qrun -l 'Check the pressure tube against Lamé stresses' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_notch_rim_sizing.py "$archive" "$FIELD_CACHE" "$HOLDOUT_FIXTURES" tube.json --phase tube
qrun -l 'Plot the notch crown meshes' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/plot_notch_rim_meshes.py "$archive" notch-rim-meshes.png
```

Use `--phase tube-controls` for the four finer uniform Gmsh tube runs. The analytic pressure test uses the repository fixtures and runs without the hexahedral reference cache.

One notch worker and one pressure worker replayed directly from the archive and matched their recorded mesh and field checks. The full Python and tool suites passed 543 tests with 17 skipped. The Rust core suite passed 75 tests with one ignored. All eleven release fixtures reproduced the cell counts, geometry and quality from the December 1 baseline. [Release fixture baseline](../corpus/2026-12-01-sleeve-tet4-release.json)

All timings were measured on one Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB usable RAM, running Linux x86-64. The configuration and settings are in the dated archive. OMEN was reachable with read-only access. Lenovo, Dell G3 and MacBook had no configured execution route from the measuring host. Measurements on those four configurations remain pending.
