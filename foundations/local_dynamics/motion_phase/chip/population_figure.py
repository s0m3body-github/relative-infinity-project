"""Draw the predicted and observed populations on the same sixty chip positions."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .populations import GRAY_SUM, forecast, readings


def draw(path):
    rows = readings()
    scores = [forecast(r) for r in rows]
    observed = np.array([r["pi_z"] / GRAY_SUM for r in rows]).reshape(6, 10)
    predicted = np.array([r["hajduch"] for r in scores], dtype=float).reshape(6, 10)
    fig, axes = plt.subplots(1, 3, figsize=(10.6, 3.6), sharey=True)
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.33, top=0.89, wspace=0.12)
    extent = (54, -54, 91.8, 27)
    titles = (
        "Measured at 120 mW",
        "From the 25-power scan",
        "Predicted minus measured",
    )
    for i, (ax, values, title) in enumerate(
        zip(axes, (observed, predicted, predicted - observed), titles)
    ):
        cmap = plt.get_cmap("viridis" if i < 2 else "RdBu_r").copy()
        cmap.set_bad("#d6d6d6")
        mesh = ax.imshow(
            values,
            vmin=0 if i < 2 else -1,
            vmax=1,
            cmap=cmap,
            interpolation="nearest",
            extent=extent,
            origin="upper",
        )
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Lateral position x (µm)")
        ax.set_xticks([40, 20, 0, -20, -40])
        ax.set_yticks([40, 60, 80])
        if i == 0:
            ax.set_ylabel("Distance from chip z (µm)")
        if i in (1, 2):
            fig.colorbar(
                mesh,
                cax=fig.add_axes(
                    (0.15, 0.16, 0.43, 0.031) if i == 1 else (0.72, 0.16, 0.23, 0.031)
                ),
                orientation="horizontal",
                label="Excited population" if i == 1 else "Population difference",
            )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=175, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, default=Path("build/chip-population/populations.png")
    )
    draw(p.parse_args().out)
