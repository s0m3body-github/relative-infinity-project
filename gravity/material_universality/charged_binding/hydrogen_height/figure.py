"""Plot the measured changes between runs and their dependence on the instrumental corrections."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .records import analysis


def draw(path):
    r = analysis()
    fig, axes = plt.subplots(
        1, 2, figsize=(10, 3.8), width_ratios=(0.83, 1.35), layout="constrained"
    )
    fig.patch.set_facecolor("white")
    ink = "#264b63"
    orange = "#b25326"
    for ax in axes:
        ax.axvline(0, color="#53616b", lw=1, ls="--", zorder=0)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", color="#e2e7ea", lw=0.6)
    ax = axes[0]
    o = r["optical"]
    ax.errorbar(
        [o["early_hz"], o["late_hz"]],
        [1, 0],
        xerr=o["errors_hz"],
        fmt="o",
        color=ink,
        capsize=4,
    )
    ax.set_yticks([1, 0], ["2003 − 1999", "Nov − May/Jun 2010"])
    ax.set(
        xlabel="Later minus earlier (Hz)",
        title="Hydrogen 1S–2S",
        ylim=(-0.6, 1.7),
        xlim=(-98, 41),
    )
    ax = axes[1]
    c = r["six_p"]["contrasts"]
    y = [2, 1, 0]
    ax.errorbar(
        [v["hz"] / 1000 for v in c],
        y,
        xerr=[v["se"] / 1000 for v in c],
        fmt="o",
        color=ink,
        capsize=4,
        label="Published, corrected",
    )
    ax.scatter(
        [v["raw_hz"] / 1000 for v in c],
        [i - 0.10 for i in y],
        s=39,
        marker="x",
        color=orange,
        label="Rebuilt from scans",
    )
    ax.scatter(
        [v["without_corrections_hz"] / 1000 for v in c],
        [i + 0.10 for i in y],
        s=26,
        marker="s",
        facecolors="white",
        edgecolors="#66737d",
        label="Before apparatus corrections",
    )
    ax.set_yticks(
        y, [r"$6P_{1/2}$    B − A", r"$6P_{1/2}$    C − A", r"$6P_{3/2}$    B − A"]
    )
    ax.set(
        xlabel="Later minus spring (kHz)",
        title="Hydrogen 2S–6P",
        ylim=(-0.5, 2.52),
        xlim=(-8, 6),
    )
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.23),
        ncols=1,
        frameon=False,
        fontsize=8,
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    draw(parser.parse_args().out)
