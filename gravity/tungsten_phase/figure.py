"""Plot the published stage geometry and phase comparisons used in the paper."""

from math import sqrt
from pathlib import Path

import matplotlib.pyplot as plt

from . import action, analyse, apparatus


def main():
    fig, (geometry, phase) = plt.subplots(
        1, 2, figsize=(7.4, 2.75), width_ratios=(1, 1.5), layout="constrained"
    )
    data = apparatus.NOMINAL
    for i, (label, pair) in enumerate((("Close", data.close), ("Far", data.far))):
        for z in pair:
            geometry.bar(
                i,
                100 * apparatus.HEIGHT,
                width=0.36,
                bottom=100 * (z - apparatus.HEIGHT / 2),
                color="#567480",
            )
            geometry.plot(i, 100 * z, "_", color="white", markersize=9)
    for z in (0, data.cloud_separation):
        geometry.axhline(100 * z, ls="--", color="#a55332", lw=1.1)
    geometry.set(
        xticks=[0, 1],
        xticklabels=["Close", "Far"],
        ylabel="Height above lower apex (cm)",
        xlim=(-0.55, 1.55),
    )
    geometry.set_title("Mass positions", loc="left", fontsize=11)
    geometry.tick_params(axis="x", length=0)
    pred, combined = analyse.published_transfer()
    # Data band is drawn separately, so the published model bar excludes counting error.
    model_sigma = sqrt(combined**2 - analyse.STAT_ERROR**2)
    phase.axvspan(-1e3 * analyse.STAT_ERROR, 1e3 * analyse.STAT_ERROR, color="#d4e8df")
    phase.axvline(0, color="#35745e", lw=0.9)
    phase.scatter((action.phase() - analyse.MEASURED) * 1000, 1, c="#245d6a", s=39)
    phase.errorbar(
        (pred - analyse.MEASURED) * 1000,
        0,
        xerr=1000 * model_sigma,
        fmt="o",
        color="#a55332",
        capsize=3,
    )
    phase.set(
        yticks=[1, 0],
        yticklabels=["Nominal model", "Published model\nwith external G"],
        ylim=(-0.65, 1.55),
        xlim=(-1.5, 0.40),
        xlabel="Prediction minus measurement (mrad)",
    )
    phase.set_title("Phase residual", loc="left", fontsize=11)
    for ax in (phase, geometry):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
    fig.savefig(Path(__file__).with_name("tungsten_phase.svg"), metadata={"Date": None})


if __name__ == "__main__":
    main()
