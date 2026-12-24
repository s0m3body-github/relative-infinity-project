"""Plot the late surface and receiver clocks from the certified tables."""

import argparse
import csv
from itertools import pairwise
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

from .collapse import TICKS


def plot(directory, output):
    with (directory / "pulses.csv").open() as f:
        pulses = list(csv.DictReader(f))
    with (directory / "events.csv").open() as f:
        event = next(
            r for r in csv.DictReader(f) if r["event"].startswith("surface marginal")
        )
    marginal = float(event["time_low_Rs_over_c"]) * TICKS / 1000
    late = [r for r in pulses if int(r["surface_tick"]) >= 188000]
    fig, (radius, intervals) = plt.subplots(
        2, 1, figsize=(7.8, 6), sharex=True, layout="constrained"
    )
    models = (
        ("linear", "Smooth Hajduch", "#155e72", "o", "-"),
        ("saturated", "Saturating work", "#b2531f", "s", "--"),
        ("gr", "GR calculation", "#193442", "o", "none"),
    )
    for model, label, color, marker, style in models:
        xs = [int(r["surface_tick"]) / 1000 for r in late]
        radii = [float(r[model + "_R_low"]) for r in late]
        appearance = {
            "color": color,
            "linestyle": style,
            "marker": marker,
            "markersize": 6 if model == "gr" else 3.5,
            "markerfacecolor": "none" if model == "gr" else color,
            "linewidth": 1.6,
        }
        radius.plot(xs, radii, label=label, **appearance)
        finite = [r for r in late if r[model + "_fate"] == "received"]
        phases = [float(r[model + "_arrival_tick_low"]) for r in finite]
        intervals.plot(
            xs[1 : len(finite)], [b - a for a, b in pairwise(phases)], **appearance
        )
    radius.axhline(1, color="0.5", linestyle=":", linewidth=1)
    radius.set_ylabel("Surface radius / $R_s$")
    radius.legend(frameon=False, loc="upper right", ncol=1)
    intervals.set_ylabel("Detector ticks between flashes")
    intervals.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))
    intervals.set_xlabel("Surface clock at emission (thousands of ticks)")
    for ax in (radius, intervals):
        ax.axvline(marginal, color="0.55", linestyle=":", linewidth=1)
        ax.spines[["top", "right"]].set_visible(False)
    intervals.text(
        marginal - 0.09,
        0.96,
        "Smooth branch reaches $R_s$",
        transform=intervals.get_xaxis_transform(),
        va="top",
        ha="right",
        fontsize=9,
    )
    fig.suptitle("Light from the last stages of a pressureless collapse", fontsize=15)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.directory, args.output)
