"""Stored optical energy during the kick and its contribution to the proper echo."""

import argparse
from fractions import Fraction as Q
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .forecast import calculate, port_corners
from .material import CONTROL, FORECAST, INPUT, START, WIDTH, sheet


def draw(out):
    fig, (left, right) = plt.subplots(
        1,
        2,
        figsize=(10, 3.8),
        layout="constrained",
        gridspec_kw={"width_ratios": [1.25, 1]},
    )
    cal = sheet(Q(INPUT["sheet_transmission"]))
    colors = ("#345b85", "#a04c21")
    labels = ("Original pulse", "Later-peaking pulse")
    corners = port_corners()
    lo, hi = (float(fn(p.absorbed for p in corners)) for fn in (min, max))
    for pulse, label, color in zip((CONTROL, FORECAST), labels, colors):
        x = np.linspace(0, 1, 181)
        fraction = np.array(
            [float(pulse.cumulative(START + WIDTH * Q(str(u)))) for u in x]
        )
        left.plot(
            x, 100 * float(cal.absorbed) * fraction, lw=2.3, color=color, label=label
        )
        left.fill_between(
            x, 100 * lo * fraction, 100 * hi * fraction, color=color, alpha=0.12
        )
        half = float(pulse.cumulative(START + WIDTH / 2))
        left.plot(0.5, 100 * float(cal.absorbed) * half, "o", color=color)
    left.axvline(0.5, ls=":", color="#77828c", zorder=0)
    left.set(
        xlabel="Fraction of pulse duration at the sheet",
        ylabel="Stored energy (% of E)",
        title="Energy held by one sheet",
        xlim=(0, 1),
    )
    left.legend(loc="upper left", frameon=False)
    data = calculate()
    for y, name, color in zip((1, 0), ("reference", "forecast"), colors):
        row = data[name]
        base = float(sum(row["transparent"]) / 2)
        mid = 1000 * (base - float(sum(row["nominal"]) / 2))
        high, low = (1000 * (base - float(z)) for z in row["finite_recoil_interval"])
        right.errorbar(
            mid,
            y,
            xerr=[[mid - low], [high - mid]],
            fmt="o",
            color=color,
            capsize=6,
            elinewidth=2.2,
            ms=7,
        )
    right.set(
        yticks=[1, 0],
        yticklabels=labels,
        ylim=(-0.6, 1.6),
        xlim=(3.55, 4.9),
        xlabel="Additional advance (0.001 GE/c⁵)",
        title="Effect of both sheets on the echo",
    )
    right.grid(axis="x", alpha=0.17)
    left.grid(axis="y", alpha=0.17)
    for p in (left, right):
        p.spines[["top", "right"]].set_visible(False)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    draw(parser.parse_args().out)
