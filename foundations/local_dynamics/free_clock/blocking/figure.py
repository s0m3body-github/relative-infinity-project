"""Plot the computed clock shifts against the certified finite reduction."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .boundary import clock
from .study import EMPTY
from .readout import clock_shift


def draw(path):
    data = Path(__file__).with_name("results")
    meshes = json.loads((data / "readings.json").read_text())
    family = json.loads((data / "family.json").read_text())
    proof = json.loads((data / "proof.json").read_text())
    lam = family["lambda_empty"]
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0), layout="constrained")
    navy, amber = "#134d68", "#a04f15"
    x = [r["simplices"] for r in meshes]
    y = [1000 * (r["loaded_clock"] - EMPTY) for r in meshes]
    ax = axes[0]
    ax.axhline(0, color="#68727b", lw=0.8)
    ax.axhline(
        1000 * (family["clocks"][-1]["clock"] - EMPTY),
        color=amber,
        ls="--",
        label="Time-refined count",
    )
    ax.plot(x, y, "o-", ms=4, color=navy, label="Finite clock")
    ax.set_xscale("log", base=2)
    ax.set_xticks(x[::2], labels=[f"{v:,}" for v in x[::2]])
    ax.set_title("Full load, finer time subdivisions", loc="left")
    ax.set_xlabel("Four-dimensional cells")
    ax.set_ylabel("Count change from empty (× 10⁻³)")
    ax.legend(frameon=False, fontsize=9)
    ax = axes[1]
    mass = [i / 1600 for i in range(65)]
    short = [1000 * clock_shift(m) for m in mass]
    error = 1000 * float(proof["mass_family"]["uniform_error"])
    ax.axhline(0, color="#68727b", lw=0.8)
    ax.fill_between(
        mass,
        [v - error for v in short],
        [v + error for v in short],
        color="#e7bb91",
        alpha=0.8,
        label="Short rule ± certified error",
    )
    ax.plot(
        mass,
        [1000 * (clock(lam, m) - EMPTY) for m in mass],
        color=navy,
        lw=2,
        label="Boundary calculation",
    )
    ax.set_xticks([0, 0.01, 0.02, 0.03, 0.04])
    ax.set_xlabel("Mass length in boundary units")
    ax.set_title("Fixed boundary, different masses", loc="left")
    ax.legend(frameon=False, fontsize=9, loc="lower left")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
    fig.savefig(path, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
