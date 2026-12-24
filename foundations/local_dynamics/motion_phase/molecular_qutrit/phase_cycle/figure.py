"""Show the figure-derived ion checks and the independently reconstructed molecular gaps."""

import argparse
import csv
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
from .calcium import forecasts, wrap

COLORS = ("#166679", "#af5525")


def draw(path, replay):
    rows = forecasts()
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.8), layout="constrained")
    for ax, run, title in zip(
        axes,
        ("delay", "transport"),
        ("Stationary calcium ion", "Calcium ion after transport"),
    ):
        r = [v for v in rows if v["run"] == run]
        phase0 = min((v["phase"] for v in r), key=abs)
        r.sort(key=lambda v: wrap(v["phase"] - phase0))
        x = np.array([np.degrees(wrap(v["phase"] - phase0)) for v in r])
        y = np.array([v["observed"] for v in r])
        cal = np.array([v["role"] == "calibration" for v in r])
        ax.axvspan(-60, 60, color="#e7eff0")
        ax.plot(
            x,
            [v["prediction"] for v in r],
            color=COLORS[0],
            label="Three-setting forecast",
        )
        ax.scatter(x[~cal], y[~cal], s=11, color="#39464d", label="Held out", zorder=3)
        ax.scatter(
            x[cal],
            y[cal],
            marker="D",
            s=30,
            color=COLORS[1],
            label="Calibration",
            zorder=4,
        )
        ax.set(
            title=title,
            xlabel="Relative phase (degrees)",
            xlim=(-185, 185),
            ylim=(-0.06, 1.08),
            xticks=[-180, -90, 0, 90, 180],
        )
    axes[0].set_ylabel("Measured state population")
    axes[0].legend(frameon=False, fontsize=8)
    ax = axes[2]
    with replay.open() as stream:
        r = list(csv.DictReader(stream))
    for j, corr in enumerate(("0.0", "0.75")):
        a, b = [
            next(
                row for row in r if row["correlation"] == corr and row["channel"] == ch
            )
            for ch in ("A/12/1122", "B/12/0011")
        ]
        gaps = [float(a[k]) - float(b[k]) for k in ("minus", "plus")]
        ax.plot(gaps, [j, j], color="#65777e", lw=1)
        ax.scatter(gaps, [j, j], color=COLORS, s=38, zorder=3)
    gap = float(a["observed"]) - float(b["observed"])
    err = float(a["allowance"]) + float(b["allowance"])
    ax.errorbar(gap, 2, xerr=err, fmt="o", color="#202b30", capsize=3)
    ax.axvline(0, color="#9eabae", lw=1, ls="--")
    ax.set(
        title="Ytterbium route ordering",
        xlabel="Signed population difference A − B",
        yticks=[0, 1, 2],
        yticklabels=["r = 0", "r = 0.75", "Measured"],
        ylim=(-0.7, 2.7),
    )
    for a in axes:
        a.spines[["right", "top"]].set_visible(False)
    fig.savefig(path, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--replay", type=Path, required=True)
    args = p.parse_args()
    draw(args.out, args.replay)
