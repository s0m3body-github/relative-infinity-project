"""Plot the two detector configurations of the triggered calcium experiment."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .study import table


def plot(folder):
    data = table(folder / "optical_readouts.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.7), layout="constrained")
    x = np.linspace(0, 1.2, 201)
    for ax, name in zip(axes, ("Grangier alpha", "Grangier visibility")):
        rows = [r for r in data if r["readout"] == name]
        ax.errorbar(
            [float(r["setting"]) for r in rows],
            [float(r["observed"]) for r in rows],
            yerr=[float(r["published_or_graphic_error"]) for r in rows],
            fmt="o",
            color="#285569",
            capsize=3,
            label="Triggered readout",
            zorder=3,
        )
        ax.set(xlabel="Mean additional cascades per gate", xlim=(0, 1.2))
        ax.grid(axis="y", alpha=0.2)
        ax.spines[["top", "right"]].set_visible(False)
    ax, bx = axes
    ax.plot(
        x, 1 - 1 / (1 + x) ** 2, color="#954921", label="Exclusive event + background"
    )
    ax.axhline(1, color="#555555", ls="--", label="Independent wave counters, floor")
    ax.set(
        ylabel="Coincidence ratio", title="One splitter, two detectors", ylim=(0, 1.1)
    )
    bx.axhspan(0.982, 0.992, color="#954921", alpha=0.13)
    bx.axhline(0.987, color="#954921", label="Ungated optical calibration")
    bx.set(ylabel="Fringe visibility", title="Recombined paths", ylim=(0.96, 1.005))
    for axis in axes:
        axis.legend(frameon=False, fontsize=8, loc="lower right")
    fig.savefig(folder / "detector_readouts.png", dpi=180)
    plt.close(fig)


def plot_paths(folder):
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 3.8), layout="constrained")
    rows = table(folder / "swap_objectives.csv")
    for name, color in (("calibrated winding", "#21717b"), ("shortest arc", "#a44728")):
        z = [r for r in rows if r["candidate"] == name]
        x = [float(r["ns"]) for r in z]
        ax.plot(
            x, [float(r["predicted"]) for r in z], color=color, label=name.capitalize()
        )
    ax.errorbar(
        x,
        [float(r["observed"]) for r in z],
        yerr=[float(r["sem"]) for r in z],
        fmt="o",
        color="#323439",
        ms=3,
        label="Held-out readout",
    )
    ax.set(
        title="Same final phase at 396 ns",
        xlabel="Duration (ns)",
        ylabel="Excited fraction",
    )
    rows = table(folder / "energy_objectives.csv")
    for name, color in (
        ("black", "#333333"),
        ("olive", "#8b7813"),
        ("orange", "#b4541a"),
    ):
        z = [r for r in rows if r["branch"] == name]
        x = [float(r["flux_turns"]) for r in z]
        bx.scatter(
            x,
            [float(r["observed"]) for r in z],
            facecolors="none",
            edgecolors=color,
            s=15,
            label="Tomographic branches" if name == "black" else None,
        )
    bx.plot(x, [float(r["ground"]) for r in z], color="#385d92", label="Lowest energy")
    bx.set(
        title="Three prepared states at each flux",
        xlabel="Flux (turns)",
        ylabel="Interaction energy (link units)",
    )
    for axis in (ax, bx):
        axis.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.23),
            frameon=False,
            fontsize=8,
            ncol=2,
        )
        axis.grid(axis="y", alpha=0.2)
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(folder / "history_objectives.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/phase-carrier"))
    folder = p.parse_args().out
    plot(folder)
    plot_paths(folder)
