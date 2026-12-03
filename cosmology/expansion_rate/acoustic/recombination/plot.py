"""Plot the measured fine-scale polarization and the frozen predictions."""

import argparse
import json
from math import sqrt
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from . import records


def draw(output):
    data, cov = records.observations()
    models = json.loads((records.HERE / "forecasts.json").read_text())
    target = np.array(data[records.CONTROLS :])
    errors = np.array([sqrt(cov[i][i]) for i in range(records.CONTROLS, len(data))])
    ell = np.array([424.5 + 50 * b for b in records.BINS[records.CONTROLS :]])
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    for ax, mask in zip(axes, (ell < 2700, ell >= 2700), strict=True):
        ax.errorbar(
            ell[mask],
            target[mask],
            yerr=errors[mask],
            fmt=".",
            color="#30363b",
            capsize=2,
            label="SPT-3G EE",
        )
        for label, name, color, line in (
            ("Electron scale from galaxies", "galaxy electron", "#ae5228", "-"),
            (
                "Ordinary electron, same late inputs",
                "ordinary electron",
                "#808587",
                ":",
            ),
            ("WMAP-calibrated standard", "WMAP standard", "#14647a", "--"),
        ):
            _, shape, _ = records.transfer(models[name]["central"]["bins"], data, cov)
            ax.plot(
                ell[mask],
                np.asarray(shape)[mask],
                line,
                color=color,
                linewidth=1.6,
                label=label,
            )
        ax.grid(axis="y", alpha=0.18)
        ax.set_xlabel("Angular multipole ℓ")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Polarization band power (μK²)")
    axes[1].set_ylabel("Polarization band power (μK²)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="outside lower center", ncols=2, fontsize=9, frameon=False
    )
    fig.suptitle("Fifty polarization bands withheld from the gain calibration")
    fig.savefig(output, dpi=165, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
