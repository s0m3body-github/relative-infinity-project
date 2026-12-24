"""Display the microscopic ring arrangements beside the published Sgr A* comparison."""

import argparse
import csv
from math import cos, pi, sin
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from . import bands, contacts, ordering, shadow


def figure(output):
    fig = plt.figure(figsize=(10.2, 3.8), layout="constrained")
    grid = fig.add_gridspec(1, 2, width_ratios=[1, 1.3])
    rings = fig.add_subplot(grid[0])
    contrast = fig.add_subplot(grid[1])
    colours = ("#307385", "#b45235")
    prepared, _ = ordering.prepare(contacts.GROUPED)
    for center, cycle, label in (
        (0, prepared, "Prepared"),
        (2.4, contacts.GROUPED, "Grouped"),
    ):
        xy = [
            (center + 0.77 * cos(pi / 2 - i * pi / 4), 0.77 * sin(pi / 2 - i * pi / 4))
            for i in range(8)
        ]
        for i, (x, y) in enumerate(xy):
            x1, y1 = xy[(i + 1) % 8]
            rings.plot([x, x1], [y, y1], color="#78818a", lw=1.6, zorder=1)
            rings.scatter(
                x,
                y,
                s=105,
                c=colours[cycle[i]],
                edgecolors="white",
                linewidths=0.8,
                zorder=2,
            )
        rings.text(center, -1.03, label, ha="center", fontsize=11)
    rings.set(xlim=(-1.1, 3.5), ylim=(-1.65, 1.2), aspect="equal")
    rings.axis("off")
    rings.legend(
        handles=[
            Line2D([], [], marker="o", color=color, lw=0, label=label)
            for color, label in zip(colours, ("Fixed site", "Gated site"), strict=True)
        ],
        loc="lower center",
        ncols=2,
        frameon=False,
        fontsize=9,
    )
    rings.set_title("Angular contact order", loc="left", fontweight="bold")
    with Path(__file__).with_name("data").joinpath("sgra.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    for y, row in enumerate(reversed(rows)):
        center = 100 * float(row["delta"])
        low = 100 * float(row["credible68_low"])
        high = 100 * float(row["credible68_high"])
        contrast.errorbar(
            center,
            y,
            xerr=[[center - low], [high - center]],
            fmt="o",
            color="#323d48",
            capsize=4,
            lw=2,
        )
    for delta, label, colour, linestyle in (
        (shadow.critical_curve(prepared)[-1], "Alternating / GR", colours[0], "--"),
        (
            shadow.critical_curve(contacts.GROUPED)[-1],
            "Grouped, timed",
            colours[1],
            "-.",
        ),
        (
            bands.critical_curve(contacts.GROUPED)[-1],
            "Grouped, continuous",
            "#655687",
            ":",
        ),
    ):
        contrast.axvline(
            100 * float((delta.low + delta.high) / 2),
            color=colour,
            ls=linestyle,
            lw=1.7,
            label=label,
        )
    contrast.set(
        yticks=[0, 1],
        yticklabels=["Keck prior", "VLTI prior"],
        ylim=(-0.6, 1.90),
        xlim=(-19, 12),
        xlabel="Shadow diameter relative to Schwarzschild (%)",
    )
    contrast.grid(axis="x", alpha=0.18)
    contrast.spines[["top", "right"]].set_visible(False)
    contrast.set_title("Sgr A* shadow inference", loc="left", fontweight="bold")
    contrast.legend(loc="upper left", ncols=2, frameon=False, fontsize=8)
    fig.savefig(output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    figure(parser.parse_args().output)
