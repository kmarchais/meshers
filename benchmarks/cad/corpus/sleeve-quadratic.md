# Curved Tet10 on a stepped sleeve

The 5 mm sleeve has a 2 mm bore. Its outer radius steps from 4 mm to 3.5 mm at height 2 mm, tapers to 3 mm over the next millimetre and stays there up to the top cap. Seven labelled faces meet at circular rims. The STEP and millimetre B-rep IGES files describe the same solid. Both meshers read each file independently.

The test prescribes displacement (0.001 |x|², 0, 0) mm at every exterior node and applies a uniform body force (−0.01, 0, 0). The isotropic material has Lamé constants λ = μ = 1. Both routes use the same isoparametric Tet10 assembly, 14-point stiffness and load quadrature, and diagonally preconditioned CG. A separate 64-point quadrature measures the strain-energy norm of the error on the meshed domain. Integrating the three annular slices gives the reference norm and exact solid volume.

Admission requires relative energy error at most 1% and relative volume error at most 0.1%. The 0.002 mm sampled distance limit is 0.4% of the smallest radial step. Both directions must pass on each face. The forward check takes 28 points per Tri6 and measures distance to a finite analytic meridian segment. The reverse check takes 481 points per swept segment, including both rims, and finds witnesses on the corresponding curved triangles. A one-to-one match between the seven tags and seven analytic faces guards against missing patches. The solver independently reconstructs shared Tet10 and Tri6 connectivity and checks positive Jacobians throughout each cell using cubic Bernstein bounds.

The native tests also check midside-node distances against each original trimmed OCC face and trace the closed meridian seam after rotation. The STEP rotation is oblique. The inch-based IGES fixture uses a quarter turn. An oblique inch-based IGES export failed the existing 1e-9 mm concentricity check before meshing.

## Results

The table reports the fastest accepted generation + assembly + solve in the tested grid. Each timing is one single-threaded observation on the Ryzen 7 7730U. Generation includes CAD import. Assembly includes the independent cell audit. The distance sampling runs outside the timed stages. Meshers uses its default minimum of 24 angular sectors. Gmsh 4.15.2 uses quadratic Delaunay tetrahedra with minimum and maximum size set to the same value.

| Format | Route | Size (mm) | Tet10 | Free DOFs | Energy error | Generation / assembly / solve (ms) | Peak MiB |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| STEP | revolution | 3.0 | 432 | 720 | 0.637% | 14.9 / 31.7 / 3.1 | 432 |
| STEP | gmsh | 1.0 | 927 | 1893 | 0.557% | 39.6 / 66.8 / 6.6 | 432 |
| IGES | revolution | 2.5 | 432 | 720 | 0.637% | 13.8 / 32.0 / 3.1 | 431 |
| IGES | gmsh | 1.0 | 933 | 1914 | 0.550% | 38.2 / 72.4 / 7.0 | 431 |

At 1 mm spacing Gmsh used fewer cells on both formats. At the stated error targets the revolution sweep admitted a coarser setting with 432 cells. Gmsh failed the Jacobian audit at sizes 2, 2.5 and 3 mm and missed the energy target at 1.5 mm. The snapshot retains all 28 attempts. The other four machine configurations remain pending because this host has no outgoing agent links. [Run data](2026-12-01-sleeve-quadratic.json)

Replay in the CAD benchmark environment with the local release binding.

```bash
qrun -l "Quadratic sleeve elasticity" --progress report --interrupt restart --check-start -- \
  env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python demos/solver/cad_sleeve_quadratic.py benchmarks/cad/corpus sleeve-quadratic.json
```
