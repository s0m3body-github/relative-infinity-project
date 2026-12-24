"""Plot the two stellar responses on shared calibrations."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    data = json.loads((out / "orbits.json").read_text())
    eclipse, pulsar, _ = data["cases"]
    names = ("mixed", "uniform", "affine", "tabulated")
    labels = [
        "Earlier mixed model",
        "Uniform sphere",
        "5/3 star, one shape",
        "5/3 star, fluid mode",
    ]
    left = data["eclipse_controls"]
    right = data["pulsar_sensitivity"]
    fig, axes = plt.subplots(
        1, 2, figsize=(9.2, 3.2), sharey=True, layout="constrained"
    )
    for ax, study, title, xlabel in zip(
        axes,
        (eclipse, pulsar),
        ("J0651 eclipse clock", "J0348 radio clock"),
        ("Period change  ($10^{-12}$ s/s)", "Period change  (fs/s)"),
        strict=True,
    ):
        ax.axvspan(
            study["metrics"]["observed_low"],
            study["metrics"]["observed_high"],
            color="#dcebd8",
            lw=0,
        )
        ax.set_title(title, loc="left", fontsize=12, weight="bold")
        ax.set_xlabel(xlabel)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(3.65, -0.65)
        ax.grid(axis="x", alpha=0.17)
    for i, name in enumerate(names):
        for ax, pair in zip(
            axes,
            (
                (left[name]["candidate"] * 1e12, left[name]["reference"] * 1e12),
                (
                    right[name]["corner_fs_s"],
                    pulsar["standard"]["metrics"]["forecast_high"],
                ),
            ),
            strict=True,
        ):
            ax.plot(pair, (i, i), color="#82888a", lw=1.2)
            ax.plot(pair[0], i, "o", color="#126973", ms=6.5)
            ax.plot(pair[1], i, "D", mfc="white", mec="#a23d21", mew=1.6, ms=5.5)
    axes[0].set_yticks(range(4), labels)
    axes[1].set_xlim(-243, -201)
    axes[1].legend(
        handles=[
            Line2D([], [], marker="o", color="#126973", ls="", label="Hajduch"),
            Line2D(
                [], [], marker="D", mfc="white", mec="#a23d21", ls="", label="Prompt GR"
            ),
            Patch(color="#dcebd8", label="Timing band"),
        ],
        loc="upper center",
        bbox_to_anchor=(-0.05, -0.27),
        frameon=False,
        ncol=3,
        fontsize=9,
    )
    fig.savefig(out / "binary-clocks.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    main()
