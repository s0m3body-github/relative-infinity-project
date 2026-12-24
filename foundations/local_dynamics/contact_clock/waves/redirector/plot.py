"""Draw the separate model and laboratory records used in the material-clock study."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from gravity.rotating_source.rotating_bars.records import measurements, report

from .material import GAMMA_T, OMEGA_T


def make(out):
    fig, (clock, bars) = plt.subplots(1, 2, figsize=(10.8, 4.1), layout="constrained")
    teal, orange = "#006a70", "#b54a19"
    time = np.linspace(0, 2, 401)
    decay = float(GAMMA_T) / 2
    frequency = np.sqrt(float(OMEGA_T) ** 2 - decay**2)

    def direct(t):
        position = np.exp(-decay * t) * (
            np.cos(frequency * t) + decay / frequency * np.sin(frequency * t)
        )
        return np.where(t >= 0, (1 - position) / 2, 0)

    prompt = direct(time)
    stored = -0.6 * prompt + 0.64 * direct(time - 1)
    for y, color, label in (
        (prompt, teal, "Direct path"),
        (stored, orange, "One stored return"),
    ):
        clock.plot(time, y, color=color, label=label, linewidth=2.3)
        clock.scatter(
            time[[200, 400]], y[[200, 400]], s=35, color=color, zorder=4, clip_on=False
        )
    clock.set(
        xlabel="Elapsed time / one-way light time",
        ylabel="Normalized returning phase",
        xlim=(0, 2.035),
        ylim=(-0.72, 1.12),
        xticks=[0, 0.5, 1, 1.5, 2],
    )
    clock.set_title("Two readings after a spring release", loc="left")
    clock.legend(frameon=False, loc="upper left")

    row = report()
    targets = [r for r in measurements() if r["rotation"] != "CW-CW"]
    for target, point, width in zip(
        targets, row["comparison"]["points"], row["widths_degrees"], strict=True
    ):
        color = teal if target["rotation"] == "CW-CCW" else orange
        marker = "o" if target["harmonic"] == 2 else "^"
        bars.errorbar(
            target["distance_mm"],
            point["hajduch_minus_observed"],
            yerr=width,
            marker=marker,
            ms=5,
            color=color,
            ecolor=color,
            capsize=2,
            linewidth=0.8,
            alpha=0.88,
        )
    bars.set(
        xlabel="Source-to-beam distance (mm)",
        ylabel="Predicted − measured phase (degrees)",
    )
    bars.set_title("Rotating tungsten bars at ETH", loc="left")
    handles = [
        Line2D([], [], color=teal, label="CW–CCW"),
        Line2D([], [], color=orange, label="CCW–CW"),
        Line2D([], [], color="#41484b", marker="o", ls="none", label="2 × shaft"),
        Line2D([], [], color="#41484b", marker="^", ls="none", label="4 × shaft"),
    ]
    bars.legend(handles=handles, ncol=2, frameon=False, fontsize=9, loc="upper left")
    for ax in (clock, bars):
        ax.axhline(0, color="#606c70", lw=0.8, zorder=0)
        ax.grid(axis="y", alpha=0.17)
        ax.spines[["top", "right"]].set_visible(False)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=175)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    make(p.parse_args().out)
