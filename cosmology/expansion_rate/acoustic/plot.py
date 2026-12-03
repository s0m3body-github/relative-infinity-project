"""Plot the measured DESI distances relative to the microwave forecast."""

import argparse
from math import sqrt
from pathlib import Path

import matplotlib.pyplot as plt

from . import distances as d


def draw(output):
    rows, cov = d.observations()
    cmb, _ = d.calibration()
    reference = d.predictions(rows, cmb)
    fig, ax = plt.subplots(figsize=(8, 4.4), layout="constrained")
    ax.axhline(0, color="#1e454c", linewidth=1.6, label="Microwave rate and ruler")
    ax.axhline(
        100 * (cmb[0] / d.LOCAL_RATE - 1),
        color="#a04721",
        linewidth=1.8,
        linestyle="--",
        label="Local-network rate, same ruler",
    )
    for kind, marker, color, label in (
        ("DM", "o", "#144d72", "Transverse"),
        ("DH", "s", "#865424", "Radial"),
        ("DV", "D", "#623d80", "Volume average"),
    ):
        indices = [i for i, row in enumerate(rows) if row.kind == kind]
        ax.errorbar(
            [rows[i].z for i in indices],
            [100 * (rows[i].value / reference[i] - 1) for i in indices],
            yerr=[100 * sqrt(cov[i][i]) / reference[i] for i in indices],
            fmt=marker,
            capsize=3,
            markersize=6,
            markerfacecolor="white",
            color=color,
            label=label,
        )
    ax.set(
        xlabel="Redshift",
        ylabel="Difference from microwave prediction (%)",
        xlim=(0.17, 2.45),
        ylim=(-11, 5),
        title="DESI distances compared with two fixed expansion rates",
    )
    ax.grid(axis="y", alpha=0.17)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.50, -0.44),
        ncols=3,
        frameon=False,
        fontsize=9,
    )
    fig.savefig(output, dpi=165, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
