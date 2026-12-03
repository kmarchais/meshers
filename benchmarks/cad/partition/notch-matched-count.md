# Tet4 meshing and FEA at comparable element counts

Four Tet4 routes meshed the same notched plate at approximately 100,000 and 195,000 cells. Within each group, the largest mesh had less than 4% more elements than the smallest. Meshers with rim growth generated meshes 5.2–7.6 times as fast as wall-refined Gmsh. The audited Fedoo pipeline was 1.39–1.63 times as fast. Meshers also gave lower local notch stress error. Uniform Gmsh gave the smallest whole-solid stress and strain-energy errors. [Measured runs and settings](2026-12-04-notch-matched-count.json)

## Computation time and accuracy at a fixed count

The tables use the median of three fresh workers per import and setting. Generation includes CAD import and extraction. The audited time includes generation, VTKHDF skin readback, Fedoo assembly, diagonally preconditioned CG, and geometry and field checks. Worker startup is outside both clocks. RMS stress errors use the unsmoothed tensor at common material points.

### Release IGES

| Target | Route | Tet4s | Generate ms | Assemble / solve s | Audited s | Rim / vertical stress | Whole-solid stress | Energy error |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 100,000 | Meshers with rim growth | 104,870 | 105 | 0.446 / 1.013 | 2.047 | 11.88% / 16.93% | 14.71% | 2.151% |
| 100,000 | Previous lattice | 102,654 | 168 | 0.406 / 0.954 | 2.064 | 14.10% / 20.42% | 14.89% | 2.141% |
| 100,000 | Wall-refined Gmsh HXT | 100,999 | 542 | 0.477 / 1.213 | 2.846 | 15.89% / 22.95% | 16.81% | 2.821% |
| 100,000 | Uniform Gmsh HXT | 101,263 | 448 | 0.475 / 1.074 | 2.577 | 31.44% / 44.03% | 12.13% | 1.482% |
| 195,000 | Meshers with rim growth | 190,055 | 159 | 0.731 / 2.109 | 3.826 | 9.67% / 13.23% | 13.07% | 1.725% |
| 195,000 | Previous lattice | 188,821 | 259 | 0.724 / 2.144 | 4.029 | 11.96% / 15.73% | 12.89% | 1.667% |
| 195,000 | Wall-refined Gmsh HXT | 186,369 | 989 | 0.943 / 2.815 | 5.864 | 12.53% / 18.41% | 15.19% | 2.305% |
| 195,000 | Uniform Gmsh HXT | 193,619 | 684 | 0.930 / 2.674 | 5.350 | 25.29% / 37.23% | 9.91% | 0.964% |

### Independently rotated STEP

The release settings spread by 7.3% at the higher count on this import. The two smaller controls were retuned by cell count alone. The repeats at the release settings and all count-tuning trials are retained in the archive.

| Target | Route | Tet4s | Generate ms | Audited s | Rim / vertical stress | Whole-solid stress | Energy error |
| --- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 100,000 | Meshers with rim growth | 104,840 | 106 | 2.000 | 11.87% / 16.96% | 14.58% | 2.123% |
| 100,000 | Previous lattice | 102,668 | 169 | 2.015 | 14.14% / 20.43% | 14.85% | 2.182% |
| 100,000 | Wall-refined Gmsh HXT | 101,341 | 602 | 2.966 | 15.88% / 23.06% | 16.87% | 2.839% |
| 100,000 | Uniform Gmsh HXT | 101,645 | 572 | 2.696 | 30.89% / 46.78% | 12.04% | 1.481% |
| 195,000 | Meshers with rim growth | 198,779 | 181 | 3.970 | 9.28% / 13.24% | 13.13% | 1.738% |
| 195,000 | Previous lattice | 191,252 | 263 | 4.046 | 13.39% / 14.62% | 12.79% | 1.641% |
| 195,000 | Wall-refined Gmsh HXT | 194,518 | 1382 | 6.483 | 12.36% / 17.78% | 14.98% | 2.248% |
| 195,000 | Uniform Gmsh HXT | 193,859 | 1107 | 5.699 | 26.14% / 38.34% | 9.74% | 0.955% |

At the higher count, Meshers with rim growth used 104,046 free DOFs on release IGES versus 113,217 for the previous lattice. Generation, assembly and solve together took 3.00 s versus 4.76 s for wall-refined Gmsh. Node counts, free DOFs and CG iterations vary with how the cells connect. On the retuned STEP comparison, the largest mesh had 3.94% more elements than the smallest.

## Geometry and shape at a fixed count

A regular tetrahedron and an equilateral triangle each score 1 under normalized MMG quality. The rim subset contains elements touching any vertex shared by the tagged cylinder and either cap. The boundary-distance column takes the greater of the sampled mesh-to-CAD and CAD-to-mesh distances. Each notch mesh reconstructed the complete tagged Tet4 exterior, had positive signed volumes, and retained eight face labels and 18 distinct adjacent face pairs.

| Release IGES target | Route | All Tet4 p05 | Rim Tet4 p05 | Exterior Tri3 p05 | Rim Tri3 p05 | Sampled distance, mm |
| --- | :---: | :---: | :---: | :---: | :---: | :---: |
| 100,000 | Meshers with rim growth | 0.714 | 0.635 | 0.932 | 0.863 | 0.00110 |
| 100,000 | Previous lattice | 0.692 | 0.627 | 0.930 | 0.863 | 0.00030 |
| 100,000 | Wall-refined Gmsh HXT | 0.464 | 0.658 | 0.934 | 0.948 | 0.00085 |
| 100,000 | Uniform Gmsh HXT | 0.466 | 0.617 | 0.948 | 0.932 | 0.00630 |
| 195,000 | Meshers with rim growth | 0.710 | 0.599 | 0.932 | 0.863 | 0.00059 |
| 195,000 | Previous lattice | 0.700 | 0.619 | 0.946 | 0.863 | 0.00016 |
| 195,000 | Wall-refined Gmsh HXT | 0.463 | 0.660 | 0.942 | 0.951 | 0.00041 |
| 195,000 | Uniform Gmsh HXT | 0.464 | 0.638 | 0.964 | 0.934 | 0.00414 |

The overall Tet4 p05 favors Meshers. Triangles incident to the rim favor both Gmsh meshes. The previous lattice had the smallest sampled boundary distance at similar counts, aided by its finer chord tolerance. The Meshers growth setting meets the geometry tolerance with larger rim chords and finer resolution extending into the material.

## Element count at a fixed FEA quality

The earlier study tried frozen settings on original, rotated and independently rotated STEP and IGES. For each route and target, this table takes the fewest cells among settings that pass on all six imports, measured by the maximum count over the six. Both targets require strain-energy error at most 2%, sampled geometry distance at most 0.01 mm and signed-volume error at most 0.1%, along with the same solver and label checks. [Six-import study](notch-rim-growth.md)

| RMS stress limits | Meshers with rim growth | Previous lattice | Wall-refined Gmsh |
| --- | :---: | :---: | :---: |
| 15% rim / 20% vertical | 81,843–84,524 | 130,010–131,315 | 182,258–183,657 |
| 10% rim / 15% vertical | 190,055–198,779 | 418,708–459,304 | 355,917–362,561 |

Rim-growth Meshers used 54–55% fewer elements than wall-refined Gmsh at the wider target and 45–47% fewer at the tight target. In the 100,000-cell comparison, both Meshers settings and wall-refined Gmsh exceeded the 2% energy limit. Uniform Gmsh passed the energy limit and missed both local stress limits. Around 195,000 cells, rim-growth Meshers met the tight joint target.

## Pressure-loaded tube

The analytic Lamé tube has 3 mm and 5 mm radii, 4 mm height and 1 MPa bore pressure. Both caps enforce zero axial displacement and slide in-plane. The table uses the three settings from the previous tube study, each repeated in three fresh workers per import. [Tube problem and results](notch-rim-growth.md#independent-pressure-test)

| Tube route | Tet4s STEP / IGES | Generate ms STEP / IGES | Audited s STEP / IGES | STEP solid / rim stress | STEP energy error |
| --- | :---: | :---: | :---: | :---: | :---: |
| Previous lattice | 31,088 / 31,088 | 78 / 78 | 0.887 / 0.867 | 8.88% / 8.23% | 0.717% |
| Meshers with rim growth | 41,375 / 41,375 | 64 / 66 | 1.122 / 1.099 | 7.60% / 8.95% | 0.685% |
| Uniform Gmsh HXT | 43,258 / 43,257 | 307 / 300 | 1.598 / 1.649 | 8.35% / 9.73% | 0.707% |

Rim-growth Meshers and Gmsh differ by less than 5% in tube element count. All three routes meet 10% RMS stress and 1% energy and expansion limits on both formats. The ungraded lattice needed the fewest elements and gave lower rim stress error than either of the two larger meshes.

## Sizing, verification and replay

Settings were screened on release IGES with cell counts within 5% of each nominal count and a maximum count spread of 5% across the four routes. Of the eligible groups, selection minimized the sum of each route’s worst ratio of local stress or energy error to its tolerance. The ratios use 10% for rim stress, 15% for vertical-edge stress and 2% for energy. The full screen and timing repeats are archived, including settings outside the count band and settings that missed a quality target.

The runs use Meshers at `fccbf722`, Gmsh 4.15.2, Fedoo 1.0.0b2 and the same independent level-21 curved Q2 reference and sample bands as the original notch study. Gmsh uses HXT with seed 1 and OCC repair disabled. Its wall-refined variant uses a piecewise linear distance-based size field. Each configuration records the software versions, thread counts, fixture hashes and exact sizing parameters. The repeats reproduced geometry and stress measurements. Notch repeats also reproduced the four solver-input array hashes.

All timings were measured on an AMD Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB usable RAM on Linux x86-64. Other configurations remain pending. OMEN has read-only access from this machine, and no execution route is configured to Lenovo, Dell G3 or MacBook.

Prepare the same `FIELD_CACHE` and `HOLDOUT_FIXTURES` directories as the rim-growth study. Use the existing release extension and run from the repository root. [Reference and holdout setup](notch-rim-growth.md#replay)

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
export PYTHONPATH="$PWD:$PYTHONPATH"
archive=benchmarks/cad/partition/2026-12-04-notch-matched-count.json
qrun -l 'Repeat count-matched Tet4 bending' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_notch_rim_sizing.py "$archive" "$FIELD_CACHE" "$HOLDOUT_FIXTURES" matched-repeats.json --phase repeats
qrun -l 'Repeat pressure tube controls' --progress report --interrupt restart --check-start 5 --wait -- python demos/solver/cad_notch_rim_sizing.py "$archive" "$FIELD_CACHE" "$HOLDOUT_FIXTURES" matched-tube.json --phase tube
```

The STEP count adjustment is replayed with the phases `holdout-count` and `holdout-final`.
