"""Plot the finite charge profiles, an atomic grid refinement, and a measured decay trace."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def rows(folder, name):
    with (folder / name).open(newline="") as fp:
        return list(csv.DictReader(fp))


def reproduce(folder):
    blue, orange = "#185a86", "#ae490e"
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    form, grid, trace = axes
    q = np.linspace(0, np.pi, 251)
    for a, color, label in (
        (0, blue, "Smooth orbital"),
        (0.8, orange, "Modulated orbital"),
    ):
        form.plot(
            q / np.pi,
            (np.cos(q / 2) ** 4 + a * np.sin(q / 2) ** 4) ** 2,
            color=color,
            label=label,
            lw=2.2,
        )
    form.set(
        xlabel="Wave number  ×  spacing / π",
        ylabel="Squared transverse current / long-wave value",
        title="Two five-column emitters",
        xlim=(0, 1),
        ylim=(-0.025, 1.05),
    )
    form.legend(fontsize=9)
    coulomb = rows(folder, "coulomb_grid.csv")
    aligned = [
        r
        for r in coulomb
        if r["half_shift_x"] == "False"
        and not (float(r["spacing_a"]) == 0.25 and float(r["half_extent_a"]) == 12)
    ]
    aligned.sort(key=lambda r: float(r["spacing_a"]))
    grid.loglog(
        [float(r["spacing_a"]) for r in aligned],
        [float(r["staggered_power"]) for r in aligned],
        "o-",
        color=blue,
        label="Coulomb bond current",
    )
    analytic = [
        r
        for r in rows(folder, "size_and_recoil.csv")
        if r["atom_recoil"] == "centred" and 0.1 <= float(r["spacing_over_a"]) <= 1
    ]
    grid.loglog(
        [float(r["spacing_over_a"]) for r in analytic],
        [float(r["electron_staggered_amplitude"]) ** 2 for r in analytic],
        ".--",
        color=orange,
        label="Binned continuum current",
    )
    grid.set(
        xlabel="Spacing / Bohr radius",
        ylabel="Squared current at alternating phase",
        title="Nucleus on a grid site",
        xlim=(0.092, 1.1),
    )
    grid.set_xticks([0.1, 0.2, 0.5, 1.0], labels=["0.1", "0.2", "0.5", "1"])
    grid.legend(fontsize=8, loc="lower right")
    beam = [r for r in rows(folder, "beam_counts.csv") if r["set"] == "4"]
    x = np.array([float(r["distance_cm"]) for r in beam])
    trace.semilogy(
        x,
        [float(r["ordinary_counts"]) for r in beam],
        color=blue,
        lw=2,
        label="Ordinary width",
    )
    trace.semilogy(
        x,
        [float(r["doubled_counts"]) for r in beam],
        "--",
        color=orange,
        lw=2,
        label="Doubled width",
    )
    trace.scatter(
        x,
        [int(r["net_counts"]) for r in beam],
        s=20,
        facecolors="white",
        edgecolors="black",
        zorder=3,
        label="Kelley T18, set 4",
    )
    trace.set(
        xlabel="Detector position downstream (cm)",
        ylabel="Lyman-α counts above background",
        title="Hydrogen in a field-free beam",
    )
    trace.legend(fontsize=8)
    for ax in axes:
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", which="major", color="0.9", lw=0.6)
    fig.savefig(folder / "charge_and_light.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    reproduce(p.parse_args().out)
