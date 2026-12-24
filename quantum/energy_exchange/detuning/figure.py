"""Plot observed swap durations and detuning-sweep rates and contrasts."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw(out):
    plt.rcParams["svg.hashsalt"] = "RIP-published-detuning"
    photon = np.genfromtxt(out / "photon_transfer.csv", delimiter=",", names=True)
    swap = np.genfromtxt(out / "chevron_transfer.csv", delimiter=",", names=True)
    fig, axes = plt.subplots(1, 3, figsize=(10.6, 3.1), layout="constrained")
    entries = [
        (
            photon["n"],
            photon["observed_ns"],
            photon["predicted_ns"],
            "Photon number",
            "Optimal pulse (ns)",
            "Number-state preparation",
        ),
        (
            swap["nominal_detuning_MHz"],
            swap["fit_rate_MHz"],
            swap["prediction_MHz"],
            "Nominal detuning (MHz)",
            "Frequency (MHz)",
            "Exchange rate",
        ),
        (
            swap["nominal_detuning_MHz"],
            swap["fit_contrast"],
            swap["prediction_contrast"],
            "Nominal detuning (MHz)",
            "Readout contrast",
            "Exchange visibility",
        ),
    ]
    for ax, (x, y, p, xlabel, ylabel, title) in zip(axes, entries, strict=True):
        ax.plot(x, p, color="#a34b2d", label="Prediction", linewidth=1.7)
        ax.scatter(x, y, s=13, color="#145e68", label="Measurement", zorder=3)
        ax.set(xlabel=xlabel, ylabel=ylabel, title=title)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=8)
    fig.savefig(out / "transfer.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    draw(p.parse_args().out)
