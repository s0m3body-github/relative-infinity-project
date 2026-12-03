"""Reproduce the delay comparison using the published broad-band data only."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .emission import DATA, pair_integral


def main(output):
    rows = json.loads(DATA.read_text())["pairs"]
    delays, measured, reference = np.array(rows, dtype=float).T
    far = (delays >= 250) & (delays <= 300)
    instant = np.array([float(pair_integral(r[0])) for r in rows])
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.9), constrained_layout=True)
    for ax, title, xlim, ylim in zip(
        axes,
        ("Symmetrized delay trace", "After the pulse peaks separate"),
        ((0, 300), (65, 300)),
        ((-4, 190), (-3, 32)),
        strict=True,
    ):
        ax.axhline(0, color="0.65", lw=0.8)
        ax.axvspan(90, 110, color="0.92", zorder=-1)
        ax.axvspan(250, 300, color="0.92", zorder=-1)
        for values, colour, style, label in (
            (instant, "#b24a19", "--", "Instantaneous power law"),
            (reference, "#256a80", "-", "Fitted two-temperature curve"),
            (measured, "0.12", "o", "Measured emission"),
        ):
            ax.plot(
                delays,
                100 * (values / values[far].mean() - 1),
                style,
                color=colour,
                ms=3.4,
                lw=1.6,
                label=label,
            )
        ax.set(xlim=xlim, ylim=ylim, xlabel="Pulse separation (fs)", title=title)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Extra visible emission above 250–300 fs (%)")
    axes[0].legend(frameon=False, loc="upper right", fontsize=8)
    fig.savefig(output, dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
