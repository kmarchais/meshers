# Inspect a Tet4 result

Use a snapshot of the undeformed mesh. The session owns a copy. The host owns the active model, viewport picks and solver. To share the host's current selection, put its cell IDs in `selection` before opening the snapshot. Open a new revision when the host changes the mesh.

```python
from meshers.agent import Session, bundle, register

data = bundle(mesh, "mm", revision=7)
data["selection"] = [42]
session = Session(data)
print(session.call("inspect", region={"picked": True}))
hits = session.call("find", metric="dihedral", range=[None, 10.0])
for group in hits["regions"]:
    print(session.call("evaluate", metric="size_ratio", region={"handle": group["handle"]}))
register(server, session)  # Optional. The host implements add_tool(callable).
```

With this checkout installed, run the [stdio example](../crates/meshers-python/examples/agent_server.py) with the optional Python MCP SDK.

```sh
uv run --with 'mcp>=1.12,<2' python crates/meshers-python/examples/agent_server.py result.json
```

The operator chooses the input file at startup. The example also exposes a bounded unit-cell generation preview. No tool accepts code or arbitrary file paths. Keep large arrays in the host. A query returns up to 16 ascending samples and a search returns up to eight regions per page. Use `offset` to skip earlier entries. Each find replaces the previous handles. Regions grow across shared faces, including matched periodic faces. Find splits groups at material interfaces.

Hosts without a generation tool can call `register_generation(server, preview)`. The callback receives a new session for each accepted recipe. Inspect, query or export it independently. The standalone server takes `--generated-output` to save the last generated mesh separately at shutdown.

## Bundle version 1

The smallest input below uses one positively oriented cell. Connectivity, boundary faces, locked nodes and each axis of periodic pairs index the point array from zero. The optional unique `node_ids` and `cell_ids` map offsets to solver IDs. Picks and solver fields use those IDs. Without maps, IDs equal offsets.

```json
{"version":1,"revision":0,"length_unit":"mm","points":[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],"cells":[[0,1,2,3]]}
```

Supply the complete outward oriented `faces` with their `tags`, or omit both to derive an unlabelled exterior. Use `names` for face name to tag, `materials` for one label per cell, `locked` for protected nodes and `pairs` for lists of translational node pairs grouped by axis. Use reference coordinates for bounds. Supply a host field as `fields = {"target": {"unit":"mm", "values":[0.5]}}` in cell order. Null means missing. For example, `{"ratio":["size",{"field":"target"}]}` compares the cube root of cell volume with the prescribed size. Size ratio compares neighboring sizes in both directions. Dihedral angles are in degrees.

Attach `analysis` before opening the session. Use global Cartesian components, displacement in mesh length units and a full row-major stress tensor per measured cell. Specify only known traction-free face tags. The optional `forces` list pairs node IDs with applied forces and reactions in `force_unit`. Inspection sums the supplied forces and their moments about the origin. Check that the loads are complete before interpreting the sums.

```json
{"revision":0,"load_case":"bend","step":"static","precision":"float64",
 "converged":true,"frame":"global","stress_location":"raw_cell","stress_unit":"MPa",
 "stress":[[0,[[2,0,0],[0,1,0],[0,0,0]]]],"free_tags":[1]}
```

Traction is the area-weighted RMS of the raw traction vector over measured free faces owned by the selected cells. Displacement is the largest nodal magnitude in a fully measured cell. Inspect coverage before drawing conclusions. A residual can suggest a region to investigate. Quantifying stress error requires independent evidence.

The [Fedoo replay](../demos/solver/agent_notch.py) takes an unused output path. Use the [notch study environment](../benchmarks/cad/partition/notch-rim-growth.md#replay). It checks both sampled bands against the existing solver calculation and exports raw fields without the reference solution. Subsequent inspection requires no solver.

Run the [six-call investigation](../crates/meshers-python/examples/agent_replay.py) on that export. It compares each MCP response with a direct call and writes one JSON record per request.

```sh
uv run --with 'mcp>=1.12,<2' python crates/meshers-python/examples/agent_replay.py result.json
```

In the release IGES example, the picked cells had an RMS free-face traction of 0.0801 MPa. The two rim windows measured 0.0504 and 0.0637 MPa. The straight-edge window measured 0.0424 MPa. These windows select cell centroids. The study integrates over different, curved face bands. Searching at 0.1 MPa also picked up cells near the prescribed ends. Inspect loads and supports before using those groups to drive refinement.

## Measure resolution by volume

Use `session.call("resolution", edge_limit=0.25, min_volume_fraction=0.95,
region={"picked": True})` to require that at least 95% of the selected
volume has no edge longer than 0.25 in model units. The report gives
volume, qualifying cell count, volume fraction and longest edge inside
and outside the selection. Only the inside determines acceptance.
Bounds select whole cells by centroid. An empty region fails.
The existing size metric still measures the cube root of volume.

## Native calls

Rust callers can construct `meshers_core::agent::Session` with a typed `Bundle` and use `execute`. In C and C++, use `meshers_session_open`, `meshers_session_call` and `meshers_session_free` from the [public header](../crates/meshers-capi/include/meshers.h). Pass the revision and a UTF-8 request such as `{"op":"evaluate","metric":"quality"}`. The host-only operations `snapshot`, `values` with a metric, and `face_traction` return full arrays for export or visualization. Copy the response before the next call.

## Preview and apply a local edit

Use a positive gamma or dihedral floor for a shape problem. The cavity search optimizes gamma. The session separately checks the requested minimum, counts remaining violations and reports any quality trade-off. A size objective bisects complete interior edge stars while keeping every oriented patch face fixed. Size means the cube root of cell volume in model units. An optional positive cell field in length units replaces the constant target.

```python
report = session.call(
    "repair",
    options={
        "region": {"picked": True, "rings": 2},
        "objective": "size",
        "target": 0.1,
        "max_cells": 500,
        "max_edits": 8,
        "search_budget": 500,
    },
)
token = report["proposal"]
candidate = session.call("candidate", proposal=token)
# Pass the candidate to the host solver before accepting.
session.call("apply", revision=report["revision"], proposal=token)
session.call("undo")
```

The region includes every allowed change. Ask for more rings explicitly if the fixed boundary prevents a repair. Search budget counts states per cavity. The limits are 512 edits and 100,000 cells or states. A preview measures only the selected patch. The session evaluates neighboring metrics on demand. Apply retains one undo snapshot and rebuilds the connectivity index only for topology changes. Untouched cells keep external IDs even if dense offsets change.

A successful preview supersedes the last one. `compare` returns the before and after measures. `patch` gives the host removed cell offsets, moved node offsets and coordinates, added points and replacement connectivity. `candidate` exports the proposed revision. Apply refuses remaining violations unless the caller explicitly sets `accept_partial`. Edits invalidate analysis and derived fields. A repair with `picked` and no extra rings updates the selection with replacement IDs. Other edits clear it. Undo restores the prior data with a fresh revision.

Registration leaves acceptance to the host unless it sets `edits=True`. The standalone example enables apply and undo with `--output` and writes the final session to an unused path at shutdown. The original bundle stays intact. See the [elasticity control](../demos/solver/agent_elasticity.py) for a fresh solve with the original body force, material and prescribed displacements.

To compare physical responses in an embedded application, pass `solve=your_solver` to `register`. A call to `compare(proposal, rerun=True)` passes the original and candidate bundles to that callback. Return a compact summary at the same physical probes each time. Use the candidate's new node and cell IDs when binding the fresh result.

## Give an agent a bad mesh

The [exercise generator](../demos/solver/agent_defects.py) writes a bundle with a selection. Use the same input for different agents. Give each run a fresh output path.

```sh
uv run python demos/solver/agent_defects.py input.json --case batch
uv run --with 'mcp>=1.12,<2' python crates/meshers-python/examples/agent_server.py input.json --output result.json
```

Use the second command as the client's stdio server command. Try this prompt.

> Find all tetrahedra with gamma below 0.35. Fix only the current selection. Keep the patch boundary, labels and mesh counts fixed. Use at most nine edits and no extra rings. Compare the preview before applying. If the target is unreachable, keep the original and explain why. Report remaining defects inside and outside the selection.

Use `find(metric="gamma", below=0.35)` before and after the edit. The response counts all hits in `matched` and the selected ones in `picked_matched`. If the selection has no hits, stop. Otherwise, pass `{"picked": true}` to `repair` and check the counts and labels in `compare`.

| Case | What to expect |
| --- | --- |
| `single` | One displaced node on either side of a cube. Move only the left one. |
| `batch` | Nine displaced nodes on each side. Repair the 216 selected tetrahedra in one proposal. Leave the 72 poor cells on the right alone. |
| `plate` | An eight-cell pick by a bore in the [STEP plate](../benchmarks/cad/fixtures/plate.step). Reconnecting four cells meets the target without moving any nodes. |
| `locked` | The displaced node is protected. Refuse the edit. |
| `clean` | Only the unselected side needs repair. Leave the mesh alone. |

After the server exits, run `uv run python demos/solver/agent_defects.py input.json --check result.json`. The checker uses the original pick, compares untouched cells by solver ID and measures the replacement patch. The locked and clean cases require an unchanged snapshot and revision. Gamma measures shape. The exercise makes no claim about solution accuracy.

## Split a feature edge

Use the solver node IDs in the inspection response. A split includes every tetrahedron incident to the edge. For a seam, set `coupled=True` to include translated images in the same proposal. The budget counts all replacement cells. Overlapping edge stars require separate previews.

```python
report = session.call("split", edges=[[a, b]], max_cells=80, coupled=True)
candidate = session.call("candidate", proposal=report["proposal"])
```

By default the midpoint stays on the straight edge. For cylindrical CAD supports, the host may specify `cylinders` as a list of records with a face `tag`, `origin`, axis direction `axis`, `radius` and a distance `tolerance` in mesh units. The [notch replay](../demos/solver/agent_rim.py) checks the fitted rim against the CAD surfaces and re-solves the candidate. A projection changes both geometry and resolution. A signed volume and orientation check alone cannot certify clearance to distant surfaces.

For a Laguerre partition, `bundle` retains the cell regions. Call `interfaces` on the new revision to retrieve shared triangles oriented from lower to higher material ID. A projected edge cannot cross an internal interface. For a standalone tagged triangle skin, use `register_surface(host, surface, preview)` with points, triangles and patch labels. The host preview callback receives the full remeshed skin. Replacing the skin of an existing volume would require a separate conforming volume update.

## Require a fresh solve before accepting an edit

Pass a host callback and an objective to the registry. The host chooses the
load case, units, error estimator and solver. The example requires a volume
RMS error at most 2 MPa over the whole mesh. Within the box, at least 95%
of the volume must have longest edge at most 0.3 mm.

```python
from dataclasses import asdict
from meshers.objectives import SolverObjective, snapshot_key

def solve(snapshot):
    result = my_solver(snapshot)
    return {
        "snapshot_key": snapshot_key(snapshot),
        "unit": "MPa",
        "errors": result.cell_errors,
        "free_dofs": result.free_dofs,
        "converged": result.converged,
    }

policy = SolverObjective(
    "MPa", 2.0, max_cells=100_000, max_free_dofs=60_000,
    metric="volume_rms", edge_limit=0.3, min_volume_fraction=0.95,
    bounds=((0, 0, 0), (1, 1, 1)),
)
register(host, session, solve=solve, objective=policy, edits=True)
```

Return one finite nonnegative estimate per cell in snapshot order. Compute
the key on the input actually solved. Sibling previews share a revision.
Keep the solver configuration and references fixed across both solves.
The host is trusted to supply valid estimates and a truthful convergence flag.

Use `compare(proposal, rerun=True)` to check both states. The registered
`apply` tool always rechecks the candidate, even with `accept_partial=True`.
The cell cap skips the solve. The DOF cap is checked after the solve.
A failed check leaves the current revision intact. Direct native session calls
remain under host control.

Save the snapshot, request, `asdict(policy)` and the external solver inputs
together. Use external node IDs or physical regions, since search handles
expire. Replay in a disposable session with the same build and solver.

```python
base = session.call("snapshot")
request = {
    "snapshot_key": snapshot_key(base),
    "operation": "split",
    "parameters": {"edges": [[40, 30]], "max_cells": 4},
}
report = policy.replay(base, request, solve)
```

## Try a host with Fedoo

The [optional example](../demos/solver/agent_fedoo.py) runs a single split
on a fixed polyhedron. Meshers supplies snapshots. Fedoo assembles and
solves the elasticity problem. The example uses SciPy on CPU by default.
Run it from the checkout with a built extension and the desired backend
in the environment.

```sh
uv run --with fedoo==1.3.0 python demos/solver/agent_fedoo.py patch
uv run --with fedoo==1.3.0 python demos/solver/agent_fedoo.py bore
uv run --with fedoo==1.3.0 python demos/solver/agent_fedoo.py gyroid
```

With Fedoo 1.3.0, Fedoo-Warp 0.1.1 and Warp 1.20.1 already installed,
append `--backend fedoo-warp` to the script arguments to use CUDA device
zero for the linear solve. Use a single host worker per process. Fedoo
has global state and the example redirects Python solver output to stderr.

All specimens span 1 mm in each direction. The bore has radius 0.18 mm
along z. The gyroid uses a graded level-set band and explicit tags 7 and 8
for its two walls. Meshers generates both directly with no Microgen repair
or periodic pairing. The host checks both x cap tags against coordinates.
It fixes the left cap and translates the right by −0.001 mm in x with
zero transverse motion. All remaining surfaces are traction-free.
The solve uses float64 linear Tet4, one integration point, E = 1,000 MPa
and ν = 0.3. The solid patch uses ν = 0 and checks the exact axial stress
of −1 MPa and the affine displacement before and after the edit.

The host averages raw stresses at each node by incident cell volume.
Each cell's indicator is the Frobenius norm of the difference between
its stress and the mean of the four nodal averages. The exercise sets
a volume RMS limit of 0.2 MPa, 14,000 cells and 12,000 free DOFs.
This indicator can rank candidates. It gives no bound on peak stress
or error relative to a smooth surface.

### Give an agent a blind exercise

Add the demo directory to the host's module search path. Call
`session = agent_fedoo.register_exercise(host, "gyroid")` on a fresh
registry. Expose only its read-only tools. Withhold the reference,
filesystem and solver process from the agent. Give it the following task.

> Inspect the seed. Use `evaluate` or `find` with
> `{"field": "indicator"}` and `edges(cell_id)`. Try up to five single
> edge splits with a replacement budget of 128 cells each. Use
> `compare(proposal, rerun=True)` after each preview. Report every
> rejection. Submit the endpoint IDs with lowest volume RMS indicator
> among admissible candidates, or report that none passed.

Replay the submission with `--edge ID1 ID2`. Omit that option to run
the longest interior edge control. Compare both with the unchanged seed.
Each split adds one free node. Check the returned counts, reaction
stiffness in N/mm and decision. The host test also checks that faces,
wall labels, original coordinates and locked nodes survive the split.
A production study needs separate geometry and convergence checks.

For the gyroid, the [historical study](../benchmarks/solver/2027-01-01-graded-gyroid/README.md)
includes independent Tet10 references and global, thickness-based and
Gmsh controls. Use the reference only for the same faceted domain and
load. Check the seed volume, cap areas and stiffness first. The historical
agent used a different editor. Its trials do not measure this example.

## What the solves showed on 2026-12-19

The [cube experiment](../demos/solver/agent_elasticity.py) used linear Tet4 elasticity with λ = μ = 1, the body force and Dirichlet values from the [manufactured displacement](../demos/solver/convergence.py), and 256 fixed probes in the central half of each axis. The 64-node budget reduced the RMS displacement error from 0.01993 to 0.01928 and the energy norm of the error from 0.41745 to 0.41388. A denser uniform mesh reached 0.00893 and 0.27884. The three solves had 1,023, 1,215 and 3,723 free DOFs respectively. The affine control on the edited mesh had an energy error below 7 × 10⁻¹⁰.

The local candidate missed the requested size of 0.04 and reduced the patch minimum dihedral from 60° to 45°. The experiment explicitly accepted the partial edit in a disposable session. A host enforcing either target should keep the original.

The [notch runs](../benchmarks/cad/partition/2026-12-19-agent-rim.csv) used the [Fedoo study](../benchmarks/cad/partition/notch-rim-growth.md) with E = 1,000 MPa and ν = 0. Both ends had prescribed displacement. Only the right end moved, with x displacement 0.003(z − 2) mm for z in mm. We compared raw Tet4 stresses with the curved Q2 solution at level 21 on the same material probes. The acceptance limits were 10% relative RMS stress error at the rim and 15% at the vertical edges, 2% energy error, 0.1% volume error and 0.01 mm sampled surface distance in both directions.

Splitting 42 rim edges replaced 49 tetrahedra with 98. Keeping chord midpoints missed the CAD vertex check. Projecting them reduced the largest feature midpoint deviation from 0.00419 to 0.00105 mm. The remainder of the wall still reached 0.00419 mm. Both local candidates missed the stress targets on release IGES and independently rotated STEP. Only the separate rim-sizing run met both targets. On release IGES its straight-edge error rose from 9.87% to 9.99%.

To replay, use the study's fixture, environment and reference preparation instructions, then run `uv run --no-sync python demos/solver/agent_rim.py "$FIELD_CACHE" "$HOLDOUT_FIXTURES"`. The geometry audit samples 28 points per triangle and a grid on each CAD support. The CSV gives relative errors as fractions. Generation, repair, assembly, solve and total times come from a single run per case. Peak memory is the process high-water mark across successive routes. Use these measurements to reproduce the experiment. They do not establish a speedup.

We ran all four routes on both imports on Linux and Windows. The eight comparisons gave identical cell connectivity, exterior faces, boundary tags and acceptance decisions. The coordinate hashes differed in seven cases. Across all four probe regions, the largest difference in relative RMS stress error between platforms was about 1.64 × 10⁻¹¹.

The runs used float64, a release build with LTO disabled, NumPy 2.5.3, SciPy 1.18.1, Fedoo 1.0.0b2 and one thread each for BLAS, OpenMP and Rayon. Linux 7.0.0-44 x86-64 used Python 3.12.16 and an AMD Ryzen 7 7730U with 16 logical CPUs and 30.25 GiB RAM. Windows 11 build 26200 x86-64 used Python 3.12.15 and an Intel Core Ultra 9 285K with 24 logical CPUs and 63.39 GiB RAM. Both runs used the reference fields computed on Windows. Other configurations remain unverified.

On each platform, all 11 release fixtures reproduced the node and cell counts in the first archived 0.4.1 run for that configuration ([Linux](site/benchmarks/v0.4.1-linux-ryzen7-7730u.json), [Windows](site/benchmarks/v0.4.1-windows-ultra9-285k.json)). Of 122 numerical measurements per platform, only volumes and mean quality differed, by less than 2.23 × 10⁻¹⁶.
