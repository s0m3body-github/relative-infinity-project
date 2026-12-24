"""Plot the independent J0348 material limit and the J0651 eclipse regression."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    opt = parser.parse_args()
    radio, _, eclipses = json.loads((opt.out / "orbits.json").read_text())["cases"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 4.35), layout="constrained")
    teal, muted, red = "#14786e", "#49627d", "#a54234"

    def bars(
        ax, values, labels, colours, limit, unit, title, threshold, threshold_label
    ):
        offset = 0.014 * limit
        ax.barh(range(len(values)), values, color=colours, height=0.52)
        ax.set_yticks(range(len(labels)), labels)
        ax.set_xlim(0, limit)
        ax.set_ylim(len(labels) - 0.35, -1)
        ax.set_xlabel(unit)
        ax.set_title(title, loc="left", fontweight="bold", pad=12)
        ax.axvline(threshold, color=red, ls="--", lw=1.6)
        ax.text(
            threshold,
            -0.66,
            threshold_label,
            color=red,
            ha="right",
            va="center",
            fontsize=9,
        )
        for i, v in enumerate(values):
            ax.text(v + offset, i, f"{v:.1f}", fontsize=10, va="center")
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.xaxis.grid(alpha=0.18)
        ax.set_axisbelow(True)

    available = [
        radio["required_compliance"]["maximum_available_rms_s"],
        *(v["rms_s"][0] for v in radio["independent_shapes_at_edge"].values()),
    ]
    bars(
        left,
        available,
        ["0.1762 M☉, 10,000 K", "0.1967 M☉, 10,623 K", "0.1967 M☉, 9,603 K"],
        [teal, muted, muted],
        355,
        "Largest RMS return time on the optical interval (s)",
        "J0348  |  How long can the star store stress?",
        radio["required_compliance"]["minimum_rms_s"],
        "At least 316.4 s required",
    )
    steps = eclipses["ablations"]
    scores = [v["chi_square"] for v in steps.values()] + [
        eclipses["standard"]["metrics"]["witness_square"]
    ]
    bars(
        right,
        scores,
        [
            "Earlier law",
            "Change junction",
            "Change stellar response",
            "Change both",
            "Prompt GR",
        ],
        [muted, teal, teal, teal, muted],
        28,
        "Joint squared timing residual",
        "J0651  |  Eight published eclipse arrivals",
        eclipses["metrics"]["threshold"],
        "Pass at or below 15.51",
    )
    fig.savefig(opt.out / "binary-overlap.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
