"""Show the withheld six-spin shifts and both frequency-reference conventions."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .records import HERE


def plot(out):
    with (HERE / "data/centers.csv").open() as f:
        rows = list(csv.DictReader(f))
    fig, axes = plt.subplots(
        2, 3, figsize=(10.2, 5.6), sharex=True, layout="constrained"
    )
    handles = None
    for q, ax in enumerate(axes.flat, 1):
        a, b = (
            [r for r in rows if int(r["spin"]) == q and r["protocol"] == kind]
            for kind in ("amplitude", "duration")
        )
        # Equivalent duration at 200 mV preserves the experimental exposure scale.
        x = np.array([2 * (float(r["amplitude_mV"]) / 200) ** 2 for r in a])
        t = np.array([float(r["duration_us"]) for r in b])
        ac = np.array([float(r["center_MHz"]) for r in a])
        bc = np.array([float(r["center_MHz"]) for r in b])
        use = np.array(
            [not ((q == 4 and j == 14) or (q == 6 and j >= 20)) for j in range(len(b))]
        )
        (l1,) = ax.plot(x, ac - ac[0], color="#177f83", lw=2)
        start = 1 if q == 4 else 0
        (l2,) = ax.plot(x[start:], ac[start:] - bc[0], ls="--", color="#a55336", lw=1.5)
        pt = ax.scatter(t[use], (bc - bc[0])[use], s=15, color="#233850", zorder=3)
        omitted = ax.scatter(
            t[~use], (bc - bc[0])[~use], marker="x", s=25, color="#9b526d", zorder=3
        )
        handles = [l1, l2, pt, omitted]
        ax.set_title(f"Q{q}", loc="left", fontsize=11)
        ax.axhline(0, color="0.65", lw=0.65, zorder=0)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set(xlim=(-0.2, 12.8))
    fig.supxlabel(
        "Programmed exposure as equivalent duration at 200 mV (µs)", fontsize=10
    )
    fig.supylabel("Resonance shift (MHz)", fontsize=10)
    fig.legend(
        handles,
        [
            "Amplitude forecast, own zero",
            "Amplitude curve, common zero",
            "Duration sweep",
            "Outside published plot",
        ],
        loc="outside upper center",
        ncols=4,
        frameon=False,
        fontsize=9,
    )
    fig.savefig(out, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "six_spins.png")
    plot(p.parse_args().out)
