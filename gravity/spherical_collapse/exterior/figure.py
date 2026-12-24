"""Plot the absolute first echo and the change in later echoes on the station clock."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def midpoint(row, field):
    return (float(row[f"{field}_low"]) + float(row[f"{field}_high"])) / 2


def figure(records, output):
    with records.open() as fp:
        rows = list(csv.DictReader(fp))
    colors = {
        "smooth": "#365369",
        "saturated": "#82713d",
        "ruler": "#187d83",
        "uniform": "#9464a5",
        "concentrated": "#bf4f30",
    }
    fig, (absolute, drift) = plt.subplots(
        1, 2, figsize=(10.5, 4.35), width_ratios=(0.88, 1.35), layout="constrained"
    )
    models = (
        ("smooth", "Smooth field and\nsurface signal"),
        ("ruler", "Changing ruler"),
        ("saturated", "Saturating work"),
    )
    for level, (law, _) in enumerate(models):
        record = next(r for r in rows if r["law"] == law and r["emission_tick"] == "0")
        x = midpoint(record, "duration_ticks")
        absolute.scatter(x, level, color=colors[law], s=42, zorder=3)
        absolute.annotate(
            f"{x:,.2f}",
            (x, level),
            xytext=(0, 12),
            textcoords="offset points",
            ha="center",
            fontsize=9,
            color=colors[law],
        )
    absolute.set(
        yticks=range(3),
        yticklabels=[label for _, label in models],
        ylim=(2.6, -0.65),
        xlim=(1296, 1395),
        xticks=[1300, 1320, 1340, 1360, 1380],
        xlabel="Round-trip duration (proper ticks)",
    )
    absolute.grid(axis="x", alpha=0.22)
    drift.axhline(
        0, color=colors["smooth"], ls="--", lw=1.5, label="Smooth and saturating laws"
    )
    for law, cloud, label, color, marker in (
        ("ruler", "uniform", "Changing ruler, both clouds", "ruler", "s"),
        ("retarded", "uniform", "Surface signal, uniform cloud", "uniform", "o"),
        (
            "retarded",
            "concentrated",
            "Surface signal, concentrated cloud",
            "concentrated",
            "^",
        ),
    ):
        selected = [r for r in rows if r["law"] == law and r["cloud"] == cloud]
        drift.plot(
            [int(r["emission_tick"]) for r in selected],
            [midpoint(r, "drift_since_first_ticks") for r in selected],
            color=colors[color],
            marker=marker,
            ms=5,
            lw=1.65,
            label=label,
        )
    drift.set(
        xlabel="Emission time on the station clock (proper ticks)",
        ylabel="Change since first echo (ticks)",
        xticks=[0, 300, 600, 900, 1200],
        yticks=[-0.2, 0, 0.4, 0.8, 1.2],
        ylim=(-0.24, 1.5),
    )
    drift.grid(axis="y", alpha=0.22)
    drift.legend(loc="upper left", frameon=False, fontsize=8.5)
    for ax, title in ((absolute, "First echo"), (drift, "Evolution during collapse")):
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(title, loc="left", fontweight="bold", pad=12)
    fig.savefig(output, dpi=180, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    figure(args.records, args.output)
