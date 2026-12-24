"""Render the measured radial profiles and the independently timed pulse forecasts."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def draw(folder):
    plt.rcParams["svg.hashsalt"] = "RIP-cavity-energy"
    data = np.genfromtxt(
        folder / "radial_profiles.csv",
        names=True,
        delimiter=",",
        dtype=None,
        encoding="utf8",
    )
    fig, axes = plt.subplots(2, 2, figsize=(7, 5.15), sharex=True, sharey=True)
    for row, method in enumerate(["Wigner", "characteristic"]):
        for col, target in enumerate([1, 2]):
            ax = axes[row, col]
            d = data[(data["method"] == method) & (data["target"] == target)]
            r = d["radius"]
            ax.axhline(0, color="#d5dfe3", lw=0.7)
            ax.plot(
                r,
                d["forecast"],
                color="#ae541b",
                lw=1.8,
                label="Square-pulse prediction",
            )
            ax.plot(
                r,
                d["reconstructed"],
                color="#14736b",
                lw=1.6,
                ls="--",
                label="Population fit",
            )
            ax.scatter(
                r, d["map"], color="#242e45", s=16, label="Archived map", zorder=4
            )
            ax.spines[["right", "top"]].set_visible(False)
            if row == 0:
                ax.set_title(f"Target {target} photon" + ("s" if target == 2 else ""))
            else:
                ax.set_xlabel("Radius in acquisition-grid units")
            if col == 0:
                ax.set_ylabel(
                    "Displaced parity" if row == 0 else "Real characteristic function"
                )
            ax.set_ylim(-1.05, 1.12)
    h, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, labels, loc="lower center", ncol=3, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.savefig(folder / "cavity_profiles.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "results")
    draw(parser.parse_args().out)
