"""Display the circuit calibration transfer using the released observations and predictions."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .analyse import table


def draw(out):
    plt.rcParams["svg.hashsalt"] = "RIP-coherent-exchange"
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.2), layout="constrained")
    spec = table(out / "frequency_transfer.csv")
    n = [int(r["n"]) for r in spec]
    axes[0].plot(
        n,
        [float(r["fixed_MHz"]) for r in spec],
        color="#a54227",
        label="Earlier calibration",
    )
    axes[0].scatter(
        n,
        [float(r["measured_MHz"]) for r in spec],
        s=16,
        color="#236768",
        label="Coherent preparation",
    )
    axes[0].set(
        xlabel="Photon number",
        ylabel="Exchange frequency (MHz)",
        title="Eleven measured peaks",
    )
    tr = [r for r in table(out / "population_transfer.csv") if r["trace"] == "2"]
    t = np.array([float(r["nominal_ns"]) for r in tr])
    axes[1].axvspan(0, 15, color="#ddd9ca", label="Preparation fit")
    axes[1].plot(
        t, [float(r["observed"]) for r in tr], lw=1.2, color="#236768", label="Measured"
    )
    axes[1].plot(
        t,
        [float(r["fixed_rate_prediction"]) for r in tr],
        lw=1.2,
        color="#a54227",
        label="Fixed exchange law",
    )
    axes[1].set(
        xlabel="Interaction duration (ns)",
        ylabel="Qubit readout probability",
        title="Second-lowest drive, first 150 ns",
        xlim=(0, 150),
        ylim=(0, 0.7),
    )
    for ax in axes:
        ax.legend(frameon=False, fontsize=8)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / "exchange.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    draw(p.parse_args().out)
