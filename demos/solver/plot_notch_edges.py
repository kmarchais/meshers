# Copyright (c) 2026 Kevin Marchais
"""Plot the Fedoo Tet4 refinement study from its archived measurements."""

import argparse
import json
from operator import itemgetter
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

SERIES = (
    ("lattice-prism", "Meshers", "#18566f", "o", "-"),
    ("lattice-fine-rim", "Meshers, tighter rim", "#188077", "s", "--"),
    ("gmsh-hxt", "Gmsh HXT", "#a14c23", "^", "-"),
    ("gmsh-field-hxt", "Gmsh HXT, finer wall", "#784b8f", "D", "--"),
)


def main() -> None:
    """Plot release-mesh energy and regional stress errors against tetrahedron count."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = json.loads(args.data.read_text())["runs"]
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 4.1))
    for route, label, color, marker, style in SERIES:
        selected = sorted(
            (r for r in rows if r["shape"] == "release" and r["route"] == route),
            key=itemgetter("level"),
        )
        count = [r["cells"] for r in selected]
        for ax, region in zip(axes, (None, "notch rim", "vertical notch rail"), strict=True):
            values = [
                100
                * (
                    r["energy_error"]
                    if region is None
                    else r["regions"][region]["stress_rms_error"]
                )
                for r in selected
            ]
            ax.loglog(
                count,
                values,
                color=color,
                linestyle=style,
                marker=marker,
                markersize=4.5,
                linewidth=1.6,
                label=label,
            )
    for ax, title, yticks in zip(
        axes,
        ("Strain energy", "Stress near the curved rim", "Stress near the vertical notch edges"),
        ([0.5, 1, 2, 4, 8], [10, 15, 20, 30, 40, 60], [15, 20, 30, 50, 75, 100]),
        strict=True,
    ):
        ax.set_title(title, fontsize=11, loc="left", pad=8)
        ax.set_xlabel("Tetrahedra")
        ax.yaxis.set_major_locator(FixedLocator(yticks))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}%"))
        ax.xaxis.set_major_locator(FixedLocator([10000, 30000, 100000, 300000]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x / 1000:g}k"))
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.grid(visible=True, which="major", linewidth=0.6, alpha=0.28)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].set_ylabel("Relative error")
    fig.suptitle(
        "Fedoo Tet4 convergence on the notched plate in bending",
        x=0.055,
        y=0.98,
        ha="left",
        fontsize=14,
    )
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="lower center",
        ncol=4,
        frameon=False,
        handlelength=2.4,
    )
    fig.subplots_adjust(left=0.065, right=0.985, top=0.79, bottom=0.24, wspace=0.29)
    fig.savefig(args.output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
