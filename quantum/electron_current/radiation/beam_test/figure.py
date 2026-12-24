"""Plot the measured survival and fixed beam-velocity forecasts for Tables 3–5."""

import argparse
from math import exp
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter

from .records import scan_results


def plot(output):
    rows = [r for r in scan_results() if r["run"] != "T18"]
    fig, ax = plt.subplots(figsize=(8.7, 5.7), layout="constrained")
    y = list(range(len(rows)))
    estimates = [r["survival"] for r in rows]
    error = [[abs(r["survival"] - r[key]) for r in rows] for key in ("lower", "upper")]
    ax.errorbar(
        estimates,
        y,
        xerr=error,
        fmt="o",
        markersize=4,
        color="#171c24",
        capsize=3,
        label="Observed with simultaneous count bounds",
        zorder=3,
    )
    for key, label, symbol, color, offset in (
        ("reference_log", "Ordinary decay at beat-fit speed", "D", "#167260", -0.17),
        ("extra_log", "Equal extra width at beat-fit speed", "x", "#b63a28", 0.12),
    ):
        ax.scatter(
            [exp(r[key]) for r in rows],
            [v + offset for v in y],
            marker=symbol,
            s=23,
            color=color,
            label=label,
            zorder=4,
        )
    ax.scatter(
        [r["cap_130"] for r in rows],
        [v + 0.13 for v in y],
        marker="<",
        s=34,
        color="#80420b",
        label="Maximum for extra width at 130 keV",
    )
    ax.set_yticks(y, [r["run"] + "  " + r["set"] for r in rows])
    ax.axhline(4.5, color=".78", linewidth=0.7)
    ax.axhline(10.5, color=".78", linewidth=0.7)
    ax.set_xscale("log")
    ax.set_xlim(0.006, 0.33)
    ax.xaxis.set_major_locator(
        FixedLocator([0.008, 0.01, 0.02, 0.04, 0.08, 0.1, 0.2, 0.3])
    )
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{100 * x:g}%"))
    ax.xaxis.set_minor_locator(FixedLocator([]))
    ax.set_ylim(len(rows) - 0.4, -0.7)
    ax.set_xlabel(
        "Far signal as a fraction of near signal, after background subtraction"
    )
    ax.grid(axis="x", alpha=0.22)
    ax.spines[["top", "right"]].set_visible(False)
    fig.legend(
        *ax.get_legend_handles_labels(),
        loc="outside lower center",
        ncols=2,
        frameon=False,
        fontsize=9,
    )
    fig.savefig(output, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    plot(p.parse_args().output)
