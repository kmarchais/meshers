# Manufactured elasticity on a CAD tetrahedron

The specimen is the part of a 6 mm cube in the half-space `x+y+z ≤ 6`. Its four corners are the origin and the three positive axis intercepts. The volume is 36 mm³. The oblique face has area 18√3 mm² and each coordinate face has area 18 mm². The STEP and solid B-rep IGES files serialize the same Open CASCADE solid from the clipped-block CAD regression fixture. Each worker reads the pinned exchange file afresh. [Input hashes](SHA256SUMS)

## Physical problem

Use millimetres, newtons and MPa. Set the isotropic Lamé constants λ = μ = 1 MPa, the length L = 6 mm and the amplitude A = 0.006 mm. The dimensionless coordinates are X = x/L, Y = y/L, Z = z/L. The prescribed displacement is

```text
u = A [sin(πX) sin(πY) sin(πZ), 0, 0].
```

All boundary nodes receive this displacement. The original CAD face tags are 1 for x = 0, 2 for x+y+z = 6 mm, 3 for z = 0 and 4 for y = 0. Only tag 2 has a nonzero prescribed displacement in its interior. The solver checks every tagged vertex against its plane before using those facets. The corner and edge nodes shared by multiple patches enter the Dirichlet system once.

The body force is `-div(λ tr(ε) I + 2μ ε)`. With `sᵢ = sin(π Xᵢ)` and `cᵢ = cos(π Xᵢ)`, its components in N/mm³ are `(μπ²A/L²) [5 s₁s₂s₃, -2 c₁c₂s₃, -2 c₁s₂c₃]`. The largest possible displacement-gradient component is πA/L, about 0.0031. Solving on coordinates x/L with unit displacement amplitude and unit moduli gives the same relative displacement and energy errors as the dimensional problem.

The displacement Tet4 assembly, four-point load quadrature, exact field, and Jacobi-preconditioned conjugate-gradient solve come from the [elasticity convergence demo](../../../demos/solver/convergence.py). CG uses relative tolerance 10⁻¹⁰, absolute tolerance 10⁻¹² and at most 10,000 iterations. The reduced system must have free DOFs and a relative residual below 2 × 10⁻⁹.

The accuracy targets are 5% relative displacement L² error and 20% relative energy-norm error. These are benchmark targets for the whole field on a linear tetrahedral mesh. The squared energy norm integrates `λ tr(ε)² + 2μ ε:ε`. We integrate both error numerators with a 4 × 4 × 4 product Gauss rule mapped from the cube to each tetrahedron and also record the original four-point error estimates. The denominators use the exact norms. On the dimensionless simplex, the squared L² norm is `1/48 - 35/(256π²)` and the squared energy norm is `5π²/48 - 25/256`. Expanding the sine squares into cosines and integrating over x+y+z ≤ 1 gives both expressions.

## Mesh checks and cost

Each mesh must preserve all four original faces, have positive oriented cells, and pass the CAD corpus checks for connectivity, conformity, winding, closed boundary, Euler characteristic and one connected component. We require relative signed volume error ≤ 10⁻⁷ and two-sided sampled distance ≤ 10⁻⁵ mm. Every tagged triangle contributes its vertices, edge midpoints and centroid for the forward distance to the trimmed OCC face. Reverse probes use the part of a 9 × 9 parameter grid inside the face and nine points per original edge, including the corners. The audit reports both directions per original tag and the distribution of MMG cell quality. [Corpus audit](../../../tools/cad_corpus.py) · [Topology and distance measurements](../metrics.py)

Meshers uses the experimental `polyhedral` method and the cutter's default snap fraction of 0.2 and four optimization passes. Gmsh 4.15.2 uses surface algorithm 6 and volume algorithm 1 (Delaunay) or 10 (HXT), seed 1, equal minimum and maximum size, default tetrahedron optimization, and no Netgen optimization. All three routes use one numerical thread and consume the original solid without a repair pass. The solver consumes the returned arrays directly.

Each spacing has three fresh-process observations per route and format. The order of the three routes rotates between repeats. The driver reports the shortest median mesh-plus-assembly-plus-solve time among the tested spacings where all repeats passed. A comparison at the same requested spacing can produce different cell counts and errors. Backend and solver module load times are recorded separately and added to the cold total. Assembly includes scaling, boundary checks, quadrature and sparse assembly. Solve includes Dirichlet reduction and CG. Error integration and the independent geometry audit run outside both totals. RSS peaks cover the worker process, including its loaded libraries.

The driver samples worker RSS every 0.1 s and terminates the worker above 2 GiB or after 120 s. Each solve admits at most 100,000 tetrahedra. Meshers applies this limit to the background grid as well. A failed check, worker exit, budget stop or missed field tolerance stays in the output.

## Replay

Install this checkout with its CAD extra, the development benchmark dependencies, SciPy, and Gmsh 4.15.2. The CAD benchmark also needs VTK and the platform's Gmsh runtime libraries. On a shared queue host, make the Workbench `pueue_progress` module available to Python. From the repository root, run

```sh
qrun -l "Compare CAD tetrahedron elasticity" --progress report --interrupt restart --check-start -- \
  python -m tools.cad_tetrahedron --output tetrahedron-elasticity.json
```

For a single smoke observation, add `--format step --route polyhedral --divisions 6 --repeats 1`. The output records hardware, UTC date, package versions, backend and benchmark hashes, numerical settings, every run, and the fastest tested qualifying spacing per route and format.
