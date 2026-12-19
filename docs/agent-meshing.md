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

A successful preview supersedes the last one. `compare` returns the before and after measures. `patch` gives the host removed cell offsets, moved node offsets and coordinates, added points and replacement connectivity. `candidate` exports the proposed revision. Apply refuses remaining violations unless the caller explicitly sets `accept_partial`. Edits invalidate analysis, selections and derived fields. Undo restores the prior data with a fresh revision.

Registration leaves acceptance to the host unless it sets `edits=True`. The standalone example enables apply and undo with `--output` and writes the final session to an unused path at shutdown. The original bundle stays intact. See the [elasticity control](../demos/solver/agent_elasticity.py) for a fresh solve with the original body force, material and prescribed displacements.

## Split a feature edge

Use the solver node IDs in the inspection response. A split includes every tetrahedron incident to the edge. For a seam, set `coupled=True` to include translated images in the same proposal. The budget counts all replacement cells. Overlapping edge stars require separate previews.

```python
report = session.call("split", edges=[[a, b]], max_cells=80, coupled=True)
candidate = session.call("candidate", proposal=report["proposal"])
```

By default the midpoint stays on the straight edge. For cylindrical CAD supports, the host may specify `cylinders` as a list of records with a face `tag`, `origin`, axis direction `axis`, `radius` and a distance `tolerance` in mesh units. The [notch replay](../demos/solver/agent_rim.py) checks the fitted rim against the CAD surfaces and re-solves the candidate. A projection changes both geometry and resolution. A signed volume and orientation check alone cannot certify clearance to distant surfaces.

For a Laguerre partition, `bundle` retains the cell regions. Call `interfaces` on the new revision to retrieve shared triangles oriented from lower to higher material ID. A projected edge cannot cross an internal interface. For a standalone tagged triangle skin, use `register_surface(host, surface, preview)` with points, triangles and patch labels. The host preview callback receives the full remeshed skin. Replacing the skin of an existing volume would require a separate conforming volume update.
