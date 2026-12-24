"""Plot the frozen forecasts against the two held-out driven records."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def plot(path, out):
    rows = np.genfromtxt(path, names=True, dtype=None, encoding="utf8", delimiter=",")
    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, constrained_layout=True)
    for ax, label, title in zip(
        axes,
        ["published", "additional"],
        ["400 published scans", "83 additional scans"],
    ):
        s = rows[rows["sample"] == label]
        ax.errorbar(
            s["target_ns"],
            s["measured"],
            yerr=s["se"],
            color="#222222",
            fmt="o",
            ms=4,
            lw=1,
            capsize=2,
            label="Measured ± 1 counting SE",
            zorder=4,
        )
        ax.plot(
            s["target_ns"],
            s["zero_detuning"],
            lw=2,
            color="#007377",
            label="Five real coordinates per orientation",
        )
        ax.plot(
            s["target_ns"],
            s["doubling"],
            ls="--",
            lw=1.5,
            color="#ae521c",
            label="One-population doubling",
        )
        ax.axhline(0.5, lw=0.8, color="gray", ls=":")
        ax.set_title(title, loc="left")
        ax.set_ylabel("Transition fraction")
        ax.set_ylim(-0.22, 1.1)
        ax.spines[["right", "top"]].set_visible(False)
    axes[0].legend(
        loc="lower center", bbox_to_anchor=(0.5, 1.1), ncol=3, fontsize=9, frameon=False
    )
    axes[1].set_xlabel("Held-out pulse duration (ns)")
    fig.savefig(out, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dir", type=Path, default=Path("build/pulse-references"))
    args = parser.parse_args()
    plot(args.dir / "forecasts.csv", args.dir / "forecasts.png")
