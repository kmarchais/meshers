# Graded gyroid under compression, 2027-01-01

This archive records the 0.3.1 research prototype. Its editor and solver
are separate from the current native session. The [Fedoo example](../../../demos/solver/agent_fedoo.py)
uses the same implicit specimen for new experiments.

The autonomous agent spent fewer free degrees of freedom to hit the
original stiffness target. Its advantage shrank at higher resolution.
A simple thickness rule produced the smallest stiffness gap under the
14,000-cell limit. The finer reference also showed that the original
target was too close to the uncertainty in the reference to certify 15%
accuracy.

## Scores

The [trial log](trials.csv) includes the seed, nine agent trials, nine
settings per control, eight follow-up brackets and one replay at equal
cost. A smaller gap is better. Each gap is 100 × |K / Kref − 1|.

| Mesh | Tet4 | Free DOFs | K (N/mm) | Original gap | Finer gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| Seed | 3,547 | 3,807 | 118.5761 | 24.89% | 26.44% |
| Gmsh HXT, best passing mesh | 7,358 | 5,748 | 114.1476 | 20.22% | 21.71% |
| Agent trial 8 | 8,494 | 7,047 | 109.1813 | 14.99% | 16.42% |
| Global, matched | 8,813 | 7,047 | 109.7389 | 15.58% | 17.01% |
| Thickness, matched | 8,503 | 7,047 | 109.8874 | 15.74% | 17.17% |
| Agent policy replay | 12,480 | 9,684 | 107.4260 | 13.15% | 14.55% |
| Global | 13,154 | 9,684 | 107.5445 | 13.27% | 14.67% |
| Thickness | 12,304 | 9,684 | 107.5641 | 13.29% | 14.69% |
| Agent trial 9 | 13,926 | 10,878 | 107.1047 | 12.81% | 14.20% |
| Global, full budget | 14,000 | 10,287 | 106.9957 | 12.69% | 14.09% |
| Thickness, full budget | 14,000 | 10,797 | 106.8664 | 12.56% | 13.95% |

We fixed the primary objective before the searches. Minimize free DOFs
at a gap of at most 15% against the original reference. The secondary
objective was minimum gap. The agent's trial 8 used 7,047 free DOFs.
The first global and thickness settings to pass used 7,896 and 7,926.
A follow-up binary search on each control's next node cap reduced those
counts to 7,503 and 7,728. The agent used 6.1% fewer DOFs than the
tighter global bracket. Trial 7 missed by 0.000091 percentage points.

The agent knew the original reference. Against the finer reference,
only its last trial passed. Both geometric controls passed at 9,684 DOFs.
Replaying the agent policy from trial 8 with a 3,408-node cap also
passed at that count. This was an extra measurement after the search.
The experiment establishes neither a minimum cost for the finer target
nor a general ranking of meshers.

## Solid and constraints

The [specimen](../../../demos/solver/agent_fedoo.py) is a nonperiodic
1 mm cube cut from a gyroid sheet. For coordinates in mm, take
X = 2π(x + 0.25), Y = 2πy, Z = 2πz and retain
|sin X cos Y + sin Y cos Z + sin Z cos X| ≤ 0.35 + 0.15x.
The grade changes the level-set band width. Physical thickness also
depends on the local gradient. Shifting the cut gave one connected
solid. The unshifted cut had three components.

Meshers generated the common seed directly with `generate_intersection`,
8 cells per axis, snap 0.2 and two optimization passes. No Microgen
backend, CAD repair, periodic constraints or later projection was used.
The comparison holds the seed's 2,810 flat triangles fixed, allowing
subdivision. For every returned mesh we matched each new triangle's
three vertices to a common parent plane and barycentric domain, checked
orientation and summed oriented areas by parent. Plane tolerance was
1e-11 mm, barycentric slack 1e-9 and absolute tolerance on twice the
area vector 1e-13 mm². We checked both wall masks, all boundary tags,
face and edge incidence, signed cells, unused nodes and total volume.
The x end areas stayed at 0.20254038 and 0.29927350 mm².

The faceted volume was 0.28724603 mm³. For comparison, integration
of the analytic band over z with a 2,048 × 2,048 midpoint grid in x,y
gave 0.27464930 mm³ (1,024² gave 0.27464956). The mesh has 4.59%
extra volume. No distance bound to the smooth gyroid was established.
These stiffness gaps describe discretization on the faceted specimen.
They cannot establish accuracy for the smooth solid or periodic moduli.

## Loads, reference and verification

Fedoo CPU solved float64 isotropic linear elasticity with affine Tet4,
E = 1,000 MPa and ν = 0.3. Clamp x = 0, prescribe (−0.001, 0, 0) mm
at x = 1 and leave the other surfaces traction-free. Divide the negative
x reaction on the moving cap by 0.001 mm to obtain K. Twice the strain
energy divided by the squared shortening gave the same K. A separate
SciPy assembly identified supports by coordinate instead of tag. It
matched all accepted Tet4 solves within 5e-12 N/mm.

Straight-sided Tet10 elements with exact four-point integration gave
the numerical references on the same solid. Each row after the seed
uses one more global bisection pass. The last change was 0.37%.
The reference still has discretization error.

| Cells | Free DOFs | K (N/mm) |
| ---: | ---: | ---: |
| 3,547 | 21,918 | 94.945379 |
| 5,518 | 31,218 | 94.533172 |
| 9,150 | 48,099 | 94.132890 |
| 14,000 | 70,221 | 93.782932 |

## Search policy and costs

The agent used Meshers MCP
operations and JavaScript. For each nominated longest edge it summed
cell volume times squared traction jump over incident tetrahedra and
divided by the square root of their count. It weighted exterior edges
by 1.5 and assigned zero to edges on either clamp. Conflicting stars
and splits that would drop MMG quality below 0.03 were skipped.
The global rule ranked edges by length. The thickness rule divided
length by the local level-set half-width at each cell centroid.

Global and thickness controls advanced through the same node caps.
For bracket rows, start from the corresponding 2,600-node mesh, except
for the equal-DOF thickness bracket, which starts at 2,300. The global
control exhausted its cell budget before its last scheduled setting.
HXT used one thread and a constant volume size in mm. It filled the seed
skin (`hxt0`) or the skin after one full global pass (`hxt1`). Four HXT
meshes failed minimum quality and were excluded before solving. This
tests a constrained fill with two prescribed skins. It leaves open how
Gmsh would perform with its own surface generation and optimization.

The archived revision hashes identify prototype meshes. Current sessions
use different edit operations and cannot replay those hashes.

One fresh process per route measured resource use on 2027-01-01.
The global and thickness routes generated their full sequences and
solved the final mesh once. HXT includes the skin pass. The recorded
agent policy solved the seed and all nine candidates. Its generation
entry covers only the final scoring and split. Its peak also includes
the equal-DOF follow-up. Wall times exclude interpreter startup, common
seed creation, reference solves, MCP traffic and model inference.
These single observations describe the work involved. They cannot
establish a speedup.

| Route | Generation (s) | Final assembly (s) | Final solve (s) | Wall (s) | Peak working set (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Agent policy | 0.245 | 0.177 | 0.512 | 24.98 | 90.0 |
| Global | 0.947 | 0.164 | 0.497 | 3.68 | 87.9 |
| Thickness | 1.146 | 0.159 | 0.547 | 3.96 | 87.8 |
| HXT, best valid | 1.068 | 0.095 | 0.177 | 3.35 | 79.8 |

Windows 11 Pro x64 build 26300, Intel Core i7-12700H, 20 logical CPUs,
34,070,847,488 bytes of RAM. OpenBLAS, MKL, OpenMP and Rayon limited to
one thread. Python 3.12.12, NumPy 2.5.5, SciPy 1.18.1, Gmsh 5.0.0,
Fedoo 1.3.0, Meshers 0.3.1 release wheel from the working tree at
`fdc532e6`, SHA-256
`12878a4038e871999e6874301a2ef3c7465fe826e24809bb2a6ee231eec83fee`.
No second host or GPU solve was measured in this CPU study.
