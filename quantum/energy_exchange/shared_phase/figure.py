"""Plot the published energy readout and the finite-register contrast calculation."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def records(folder, name):
    with (folder / name).open() as stream:
        return list(csv.DictReader(stream))


def main(folder):
    energy = records(folder, "energy_predictions.csv")
    lag = records(folder, "loop_cutoffs.csv")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 4.1), layout="constrained")
    colors = ("#242a30", "#8b7716", "#b94c08")
    u = np.linspace(-1, 1, 501)
    for (branch, m), color in zip((("black", 0), ("olive", 1), ("orange", -1)), colors):
        rows = [r for r in energy if r["branch"] == branch]
        ax.plot(u, 2 * np.cos(2 * np.pi * (u + m) / 3), color=color, lw=1.4,
                label="Ideal exchange" if m == 0 else None)
        ax.scatter([float(r["flux_turns"]) for r in rows],
                   [float(r["observed"]) for r in rows], s=18,
                   facecolors="white", edgecolors=color, linewidths=1.1, zorder=3,
                   label="Tomographic energy" if m == 0 else None)
    ax.set(xlabel="Flux around the loop (turns)", ylabel="Interaction energy (link units)",
           title="Three one-excitation branches", xlim=(-1.05, 1.05), ylim=(-2.25, 2.25),
           xticks=[-1, -0.5, 0, 0.5, 1])
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.43), ncol=2, frameon=False)
    cuts = [r for r in lag if int(r["max_lag"]) <= 7]
    bx.semilogy([int(r["max_lag"]) for r in cuts], [float(r["uniform_upper"]) for r in cuts],
                "o-", color="#17606a", label="Upper bound, all phases and times")
    bx.axhline(0.001, linestyle="--", color="#a64630", label="Target 0.001")
    bx.set(xlabel="Largest occupation difference retained in the sum",
           ylabel="Absolute contrast difference", title="Error from shortening the detector sum",
           xticks=range(8), ylim=(3e-12, 3))
    bx.legend(loc="lower center", bbox_to_anchor=(0.5, -0.43), frameon=False)
    for axis in (ax, bx):
        axis.grid(axis="y", alpha=0.2)
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(folder / "relative_phase.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/shared-phase"))
    main(parser.parse_args().out)
