"""Plot the measured matter-wave acceleration and the two optical exchange bands."""

import argparse
from math import pi
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .records import fiber_bands, held_atom


def figure(output):
    atom = held_atom()
    fiber = fiber_bands()
    points = fiber["comparison"]["points"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.5, 4.2), layout="constrained")
    ink, blue, orange = "#243842", "#246b94", "#a44718"
    for ax in (left, right):
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", color="#e4e6e5", linewidth=0.7)
        ax.set_axisbelow(True)
    left.set_title("Held caesium near tungsten", loc="left", fontweight="bold")
    groups = atom["separation_groups"]
    left.axhspan(34.2, 36.2, color=blue, alpha=0.16, label="Source prediction ± 1 s.e.")
    left.axhline(35.2, color=blue, linewidth=1.3)
    left.errorbar(
        range(3),
        [r["observed_nm_s2"] for r in groups],
        yerr=[r["stat_se"] for r in groups],
        fmt="o",
        color=ink,
        capsize=4,
        label="Separation means ± statistical s.e.",
    )
    (combined,) = atom["comparison"]["points"]
    left.errorbar(
        3.35,
        combined["observed"],
        yerr=combined["observed_se"],
        fmt="D",
        color=orange,
        capsize=4,
        label="Published mean ± combined s.e.",
    )
    left.set(
        xticks=[0, 1, 2, 3.35],
        xticklabels=["4.25", "6.59", "9.41", "Pooled"],
        xlim=(-0.48, 3.87),
        ylim=(0, 60),
        xlabel="Held-arm separation (µm)",
        ylabel="Attraction towards source (nm/s²)",
    )
    left.legend(loc="lower center", fontsize=8, frameon=False)
    right.set_title("Coupled optical loops", loc="left", fontweight="bold")
    q = np.linspace(-1, 1, 240)
    for split, (phase, color, marker) in enumerate(
        ((0.5, blue, "o"), (0.8, orange, "s"))
    ):
        right.plot(
            q,
            np.arccos((np.cos(pi * q) - np.cos(pi * phase)) / 2) / pi,
            color=color,
            label=rf"$\phi={phase:.1f}\pi$",
            linewidth=1.6,
        )
        group = points[split * 8 : (split + 1) * 8]
        right.scatter(
            np.arange(-7, 8, 2) / 8,
            [p["observed"] for p in group],
            s=28,
            marker=marker,
            edgecolor=color,
            facecolor="white",
            linewidth=1.2,
            zorder=3,
        )
    right.plot(
        q,
        np.arccos((np.cos(pi * q) - 1) / 2) / pi,
        ls="--",
        color="#747a77",
        linewidth=1,
        label="Modulator off",
    )
    right.set(
        xlim=(-1.04, 1.04),
        ylim=(0, 1.04),
        xlabel="Quasimomentum Q / π",
        ylabel="Absolute quasienergy / π",
    )
    right.legend(loc="lower right", frameon=False, fontsize=8)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    figure(parser.parse_args().out)
