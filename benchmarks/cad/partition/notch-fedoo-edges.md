# How CAD edges affect Tet4 bending stresses

On a plate with a semicircular notch, the 50,194-cell Meshers mesh reproduced strain energy within 1.86% and the weighted notch-wall stress within 1.62%. Its unsmoothed stress tensor near the curved rim still had 30.3% relative RMS error. Uniform Gmsh HXT at 51,552 cells gave 35.9% in the same band, despite scoring higher on the triangles that touch CAD edges. Both meshes gave about 10% along a straight cap edge away from the notch. The independent STEP rotation reproduced the ordering. [All 40 Fedoo solves and reference refinements](2026-12-03-fedoo-notch-edges.json)

The [Tet4 rim-sizing study](notch-rim-growth.md) extends this comparison to a 10% rim-stress target with local cap refinement and wall-refined Gmsh controls.

## Where refinement helped

The rim follows the semicircle where the notch wall meets the top and bottom faces. The vertical edges run through the plate thickness where the notch meets the front face. Each error below compares the full element stress tensor with the independent curved-hexahedron solution at the same physical points. Triangle p05 is the fifth percentile of normalized MMG triangle shape among exterior triangles with at least one node on a CAD feature edge. An equilateral triangle scores one.

| Release IGES | Tet4s | Edge triangle p05 | Energy error | Straight edge | Curved rim | Vertical edges |
|---|---:|---:|---:|---:|---:|---:|
| Meshers, 0.39 mm cap | 50,194 | 0.862 | 1.86% | 9.86% | 30.28% | 47.24% |
| Gmsh HXT, 0.31 mm uniform | 51,552 | 0.937 | 2.29% | 9.96% | 35.88% | 55.60% |
| Meshers, same cap with tighter rim | 63,837 | 0.863 | 1.77% | 10.10% | 19.65% | 28.68% |
| Gmsh HXT, 0.30 mm bulk and 0.18 mm wall | 89,238 | 0.939 | 1.85% | 9.36% | 24.73% | 34.69% |

Changing only the requested Meshers chord tolerance from 0.0045 to 0.001125 mm reduced the measured rim chord deviation from 0.00419 to 0.00110 mm. Refinement added 27% more tetrahedra. The error fell around the notch and changed little along the remote straight edge. On independent STEP, rim error fell from 30.34% to 18.88% and vertical-edge error fell from 47.52% to 26.03%. This intervention changes local resolution, cell arrangement and curvature error together. Attributing that improvement to triangle shape alone would require holding the local spacing and geometry fixed.

The caps carry zero applied traction. On the release mesh, the area-weighted RMS of the computed traction near the rim fell from 0.0695 to 0.0410 MPa with the tighter chord tolerance. It stayed near 0.042 MPa along the straight edge. Uniform and wall-refined Gmsh gave 0.0887 and 0.0628 MPa near the rim. This check uses the raw tensor in the Tet4 incident to each tagged cap triangle and the exact free-surface condition. A six-point triangle rule samples the bands on both caps.

## Rates and cost

![Relative energy and local stress errors versus tetrahedral count for four Tet4 refinement series on the release IGES plate.](2026-12-03-fedoo-notch-edges.png)

The table gives measured orders on release IGES. Each entry is the fitted slope of log(error) against log(effective spacing) over the three finest meshes of a five-level series, with effective spacing equal to the cube root of the mean tetrahedron volume. The energy column measures the error in scalar strain energy. The displacement and stress columns use sampled relative RMS errors. The slope describes this range of mesh sizes.

| Route | Energy | Displacement, whole solid | Stress, whole solid | Straight edge | Curved rim | Vertical edges |
|---|---:|---:|---:|---:|---:|---:|
| Meshers | 2.02 | 1.97 | 0.98 | 0.96 | 0.86 | 1.12 |
| Meshers, tighter rim | 2.04 | 2.02 | 1.02 | 1.06 | 0.67 | 0.72 |
| Gmsh HXT | 1.97 | 1.93 | 1.01 | 1.04 | 0.79 | 0.85 |
| Gmsh HXT, finer wall | 2.00 | 2.04 | 1.04 | 0.96 | 0.87 | 0.84 |

Across the release series, halving effective spacing cut energy error by about a factor of four. Rim stress converged more slowly. On the finest Meshers mesh with tighter rim spacing, energy error reached 0.50% and rim stress error reached 13.01% (402,587 Tet4s). Wall-refined Gmsh reached 0.52% and 14.19% (605,779 Tet4s). None of the tested settings reached 10% rim stress error on either import. Averaging over a feature can give a different impression. On the baseline Meshers mesh, the signed mean hoop stress near the notch crown agreed within 0.99%.

| Release IGES setting | Free DOFs | Generate ms | Fedoo assembly ms | Solve ms | Audited total s | Peak MiB |
|---|---:|---:|---:|---:|---:|---:|
| Meshers, 0.39 mm | 28,086 | 77 | 188 | 311 | 0.83 | 666 |
| Uniform Gmsh, 0.31 mm | 29,256 | 238 | 232 | 393 | 1.15 | 690 |
| Meshers, 0.39 mm, tighter rim | 36,807 | 88 | 256 | 467 | 1.13 | 705 |
| Wall-refined Gmsh, 0.30/0.18 mm | 49,764 | 408 | 449 | 919 | 2.25 | 801 |

Using 20% rim RMS error as a retrospective comparison, the fastest tested Meshers setting on both imports used 0.39 mm cap spacing and 0.001125 mm chord tolerance. It took 1.13 s on release IGES and 1.15 s on holdout STEP. The fastest tested Gmsh setting under the same threshold took 6.95 and 7.38 s, with 237,942 and 240,417 cells. All four passed the 0.01 mm sampled geometry limit. This timing comparison covers the four sizing series in the figure.

Each timing is one fresh process on a Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB usable RAM, running Linux x86-64. Timed generation includes CAD import and extraction with both bindings preloaded. Assembly includes problem and boundary-condition setup. The audited total includes VTKHDF skin readback, solving, equilibrium and geometry checks, and field sampling. Peak RSS is the worker high-water mark sampled after the solve and stress interpolation. Measurements on OMEN, Lenovo, Dell G3 and MacBook remain pending. The measuring host has no outgoing agent link.

## Problem and reference

The plate is 12 × 8 × 4 mm, with a 1.5 mm radius notch centered at (4, 0) in specimen coordinates. The material is isotropic with Young's modulus 1,000 MPa and Poisson's ratio zero. The end at x = 0 is clamped. The end at x = 12 has prescribed displacement (0.003(z − 2), 0, 0) mm. The other surfaces are traction-free. Fedoo 1.0.0b2 assembles small-strain, four-node tetrahedra with one integration point. Stresses are constant within each cell. The solve uses diagonally preconditioned CG with relative tolerance 1e−10. Recovering the stress tensor separately from the nodal displacement gradient checked Fedoo's Gauss-point stresses at every sampled owner.

A scikit-fem 12.0.2 vector Q2 hexahedral model uses the analytic notch geometry, curved quadratic boundary faces, radial grading and independent assembly. The four reference meshes had 17,415, 34,485, 95,985 and 205,485 displacement DOFs. The finest gave 0.05284361 N·mm strain energy, 0.1859219 MPa thickness-weighted wall stress and 0.1650072 MPa signed crown stress. The last reference refinement changed the stress field by 0.75% across the solid, 3.49% in the rim, 0.46% along the straight edge and 4.79% at the vertical edges. These changes measure reference sensitivity. Re-evaluating the 40 meshes against the previous reference changed the reported rim errors by at most 0.60 percentage points and vertical-edge errors by at most 0.81 points. Halving the probes in each region changed the reported stress errors by at most 0.47 points.

Each region uses a fixed scrambled Sobol sequence, uniform in volume. Every probe has a verified owner in both the Tet4 and curved reference mesh. Relative stress RMS means the square root of the sum of squared tensor differences divided by the square root of the sum of squared reference tensors. The norm includes both symmetric off-diagonal entries. The reference RMS stress was 0.535 MPa across the plate, 0.277 MPa at the rim, 0.689 MPa along the straight edge and 0.112 MPa at the vertical edges. Each percentage uses the stress scale in its own region.

- The whole-solid sample uses 3,943 probes. All regions exclude the innermost 0.01 mm next to the curved CAD wall so every mesh represents the sampled material.
- The rim sample uses 4,006 probes at radii 1.51–1.90 mm, within 0.40 mm of either cap. The signed crown mean uses the middle 60° of this band and reverses the lower cap's sign.
- The straight-edge sample uses 4,096 probes within 0.40 mm of the back face and either cap, at x = 1–11 mm. The 4,059 vertical-edge probes lie within material-side quarter cylinders of radius 0.40 mm at the two ends of the semicircle.

For a design governed by notch stress, the rim and vertical-edge curves give a direct mesh-refinement check. A displacement, energy or averaged wall-stress tolerance can pass much earlier. This experiment evaluates a finite-width band under bending. Peak stress and fatigue life would require a separate convergence study.

All 40 meshes had positive signed Tet4 volumes, retained the eight solver face labels and 18 distinct adjacent tag pairs, and met the earlier 0.1% volume tolerance. Nine coarse settings exceeded the 0.01 mm sampled two-sided surface-distance limit. The refinement curves include them. Feature-edge vertices lay within 7e−9 mm of their paired CAD supports. Every relative free-equation residual was below 1.0e−10. For six meshes shared with the earlier independent Tet4 assembly, energy and weighted wall stress agreed within 1.5e−10 relative on identical counts and fixture hashes. [Earlier Tet4 study](prism-tet4-quality.md)

## Replay

Use the release Meshers build at `151854ab`, Gmsh 4.15.2, Fedoo 1.0.0b2 and Simcoon 2.6.0 with the CAD/VTKHDF and scikit-fem dependencies of the [notch bending benchmark](notch-bending.md). Use the study scripts from this report's revision. Prepare the rotated STEP holdout with the [independent rotation parameters](../2026-12-01/sweep-rss/fine-notch.md#replay). Set `HOLDOUT_FIXTURES` to its directory and `FIELD_CACHE` to a scratch directory. The JSON includes fixture and extension hashes, the individual meshing settings, software versions and thread counts.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
qrun -l 'Notch Q2 reference fields' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_notch_fedoo.py reference "$FIELD_CACHE"
qrun -l 'Notch Tet4 field convergence' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_notch_fedoo.py compare "$FIELD_CACHE" "$HOLDOUT_FIXTURES" notch-edges.json
python demos/solver/plot_notch_edges.py notch-edges.json notch-edges.png
```
