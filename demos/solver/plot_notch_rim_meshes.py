# Copyright (c) 2026 Kevin Marchais
"""Rebuild the tight release IGES meshes and plot their solver-read upper caps."""

import argparse
import hashlib
import json
from pathlib import Path

import cad_notch_transfer as transfer
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import Rectangle
from meshers.intersection import _signed_quality  # ruff: ignore[import-private-name] - signed Tet4 MMG score.
from OCP.gp import gp_Cylinder
from pueue_progress import Job

from benchmarks.cad.metrics import triangle_quality

LOW = np.array([3.25, 1.15])
HIGH = np.array([4.75, 2.15])
INK = "#263f4a"
MUTED = "#50636a"
RIM = "#a44724"
ROUTES = {"previous": "Previous lattice", "native": "Lattice with rim growth", "Gmsh": "Gmsh HXT"}


def _cap_mesh(case: dict, run: dict) -> dict:
    def extract(
        points: np.ndarray,
        cells: np.ndarray,
        faces: np.ndarray,
        tags: np.ndarray,
        supports: list,
        *_: object,
    ) -> dict:
        for key, array in (("points", points), ("cells", cells), ("faces", faces), ("tags", tags)):
            if hashlib.sha256(np.ascontiguousarray(array)).hexdigest() != run["array_sha256"][key]:
                message = f"{case['name']} {key} differ from the solver input"
                raise ValueError(message)
        (wall,) = [i for i, support in enumerate(supports, 1) if isinstance(support, gp_Cylinder)]
        caps = {
            round(s.Location().Z()): i
            for i, s in enumerate(supports, 1)
            if i != wall and np.isclose(abs(s.Axis().Direction().Z()), 1)
        }
        cap = faces[tags == caps[4]]
        np.testing.assert_allclose(points[cap, 2], 4, rtol=0, atol=1e-8)
        rim = np.intersect1d(faces[tags == wall], faces[np.isin(tags, [caps[0], caps[4]])])
        np.testing.assert_allclose(np.hypot(points[rim, 0] - 4, points[rim, 1]), 1.5, atol=1e-8)
        on_rim = np.zeros(len(points), dtype=bool)
        on_rim[rim] = True
        tet_scores = _signed_quality(points[cells[on_rim[cells].any(axis=1)]])
        tri_scores = triangle_quality(points[faces[on_rim[faces].any(axis=1)]])
        triangles = points[cap, :2]
        visible = ((triangles.max(axis=1) >= LOW) & (triangles.min(axis=1) <= HIGH)).all(axis=1)
        centers = triangles.mean(axis=1)
        edges = np.sort(cap[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
        edges, counts = np.unique(edges, axis=0, return_counts=True)
        return {
            "triangles": triangles[visible],
            "outline": points[edges[counts == 1], :2],
            "stats": {
                "cap_triangles": len(cap),
                "tetrahedra": len(cells),
                "centers_in_window": int(((centers >= LOW) & (centers <= HIGH)).all(axis=1).sum()),
                "rim_nodes": len(rim),
                "rim_tet4": len(tet_scores),
                "rim_tet4_p05": float(np.quantile(tet_scores, 0.05)),
                "rim_tri3": len(tri_scores),
                "rim_tri3_p05": float(np.quantile(tri_scores, 0.05)),
            },
        }

    return transfer.measure(
        "release",
        "iges",
        0,
        None,
        settings=[(case["route"], case["size"], case["wall"])],
        solve=extract,
        extent_mm=case.get("transition", 3),
        rim_growth=case.get("growth"),
        order=1,
    )


def _draw(meshes: list[dict], output: Path) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(10.8, 4.65))
    fig.subplots_adjust(left=0.062, right=0.983, bottom=0.16, top=0.66, wspace=0.105)
    fig.text(0.062, 0.94, "Tet4 meshes at the notch crown", fontsize=20, color=INK, va="top")
    fig.text(
        0.063,
        0.835,
        "Release IGES   ·   Upper cap at z = 4 mm   ·   RMS stress error ≤10% at rim, ≤15% at rail",
        fontsize=10,
        color=MUTED,
    )
    locator = fig.add_axes((0.82, 0.769, 0.16, 0.2), aspect="equal")
    locator.add_collection(LineCollection(meshes[0]["outline"], colors=INK, linewidths=1))
    locator.add_patch(Rectangle(LOW, *(HIGH - LOW), facecolor="#f4d0be", edgecolor=RIM, lw=1.2))
    locator.autoscale()
    locator.set_axis_off()

    for ax, title, mesh in zip(axes, ROUTES.values(), meshes, strict=True):
        ax.set_aspect("equal")
        ax.set(
            xlim=(LOW[0], HIGH[0]),
            ylim=(LOW[1], HIGH[1]),
            xticks=[3.5, 4, 4.5],
            yticks=[1.25, 1.5, 1.75, 2],
        )
        ax.add_collection(
            PolyCollection(
                mesh["triangles"],
                facecolors="#eaf1f2",
                edgecolors=INK,
                linewidths=0.43,
                joinstyle="round",
            ),
        )
        ax.add_collection(LineCollection(mesh["outline"], colors=RIM, linewidths=1.1))
        ax.set_title(title, fontsize=12, color=INK, weight="semibold", loc="left", pad=23)
        ax.text(
            0,
            1.026,
            f"{mesh['stats']['tetrahedra']:,} tetrahedra · "
            f"{mesh['stats']['cap_triangles']:,} upper-cap triangles",
            transform=ax.transAxes,
            fontsize=8.2,
            color=MUTED,
        )
        ax.tick_params(labelsize=8, length=3, width=0.6, colors=MUTED, pad=3)
        for spine in ax.spines.values():
            spine.set_color("#92a1a5")
            spine.set_linewidth(0.55)
    axes[0].set_ylabel("Specimen y (mm)", fontsize=9, color=INK)
    for ax in axes[1:]:
        ax.tick_params(axis="y", labelleft=False)
    axes[1].set_xlabel("Specimen x (mm)", fontsize=9, color=INK)
    fig.savefig(output, dpi=300, facecolor="white", bbox_inches="tight", pad_inches=0.13)
    plt.close(fig)


def main() -> None:
    """Regenerate the selected meshes and save the comparison."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Tet4 rim study archive with frozen finalists")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    archive = json.loads(args.archive.read_text())
    study = archive["studies"]["transfer"]
    rows = {
        case["name"]: (case, run)
        for case, run in zip(study["cases"], study["runs"], strict=True)
        if (case["shape"], case["format"]) == ("release", "iges")
    }
    meshes = []
    with Job(parts=[*ROUTES.values(), "Figure"]) as job:
        for key, title in ROUTES.items():
            case, run = rows[archive["finalists"][f"tight {key}"]]
            with job.part(title) as part:
                part.update(0, f"Replay {case['name']}", tetrahedra=run["cells"], force=True)
                mesh = _cap_mesh(case, run)
                meshes.append(mesh)
                part.update(
                    1,
                    "Verified solver input",
                    rim_nodes=mesh["stats"]["rim_nodes"],
                    force=True,
                )
            job.result(title, **mesh["stats"])
        with job.part("Figure") as part:
            part.update(0, "Draw cap triangles", panels=len(meshes), force=True)
            _draw(meshes, args.output)
        job.update(1, "Saved upper-cap comparison", panels=len(meshes), force=True)


if __name__ == "__main__":
    main()
