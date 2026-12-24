"""Draw the timing signature, the polarization check and the independent Parkes transfer."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from . import orbit, timing


def draw(out):
    polar = json.loads((out / "polarization.json").read_text())
    geom = json.loads((out / "geometry.json").read_text())
    case = geom["cases"][1]
    fig, ax = plt.subplots(
        1, 3, figsize=(13.2, 4.2), layout="constrained", width_ratios=(1.03, 1.12, 1.05)
    )
    navy, teal, clay = "#223d61", "#20796b", "#aa512c"
    phase = np.linspace(0, 1, 601)
    heavy, light = [orbit.parameters(m) for m in orbit.MASSES]
    ax[0].plot(
        phase,
        timing.wave(*light, 2 * np.pi * phase) - timing.wave(*heavy, 2 * np.pi * phase),
        color=navy,
        lw=2,
    )
    ax[0].axhline(0, color="0.7", lw=0.8)
    ax[0].set(
        xlabel="Orbital phase (cycles)",
        ylabel="Light minus heavy delay (ns)",
        xlim=(0, 1),
        title="Pulse timing",
    )
    ax[0].annotate(
        "Conjunction",
        (0.25, 4.17),
        (0.40, 3.8),
        arrowprops={"arrowstyle": "-", "color": navy},
        fontsize=9,
    )
    labels = [
        "Effelsberg",
        "MeerKAT\none angle per band",
        "MeerKAT\ntwo pulse components",
    ]
    for row, (label, key) in enumerate(
        zip(labels, ("effelsberg", "meerkat", "separate_component_angles"))
    ):
        a, b = polar[key]
        dx = b["chi2"] - a["chi2"]
        ax[1].barh(row, dx, color=teal if dx > 0 else clay, height=0.43)
        ax[1].text(
            dx + (0.12 if dx > 0 else -0.12),
            row,
            f"{dx:+.2f}",
            ha="left" if dx > 0 else "right",
            va="center",
            fontsize=9,
        )
    ax[1].axvline(0, color="0.35", lw=0.9)
    ax[1].set(
        yticks=range(3),
        yticklabels=labels,
        xlabel="χ² at light mass minus χ² at heavy mass",
        xlim=(-4.4, 6.6),
        title="Radio polarization",
    )
    ax[1].invert_yaxis()
    x = [
        case["conversion_us"],
        case["chime_2013_difference_us"],
        case["measured_difference_us"],
    ]
    e = [case["drift_bound_us"], 0.0, case["measured_sd_us"]]
    for j in range(3):
        ax[2].errorbar(
            j, x[j], yerr=e[j], fmt="o", capsize=5, color=[navy, teal, clay][j], ms=7
        )
        ax[2].text(j, x[j] + e[j] + 0.32, f"{x[j]:+.2f}", ha="center", fontsize=9)
    ax[2].set(
        xticks=range(3),
        xticklabels=["Transfer\nmodel", "CHIME +\nearlier data", "Parkes"],
        ylabel="Projected light-time change (µs)",
        title="Change from the 2013 orbit",
        ylim=(0, 11.3),
        xlim=(-0.48, 2.48),
    )
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(labelsize=9)
        a.title.set_fontweight("bold")
    fig.savefig(out / "inclination.png", dpi=160, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    draw(parser.parse_args().out)
