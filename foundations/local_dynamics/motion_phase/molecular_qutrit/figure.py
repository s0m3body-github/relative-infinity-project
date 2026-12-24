"""Research figure for the independent phase forecasts and common-state fits."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from . import study, witness
from .records import STATES, calibrated


def draw(path):
    rows = calibrated()
    data = list(study.forecasts(rows))
    figure, (ax, bx) = plt.subplots(1, 2, figsize=(10.7, 4.2), layout="constrained")
    labels = ["0", "1", "2", "0 − i1", "1 − i2"]
    for route, dx, colour in (("A", -0.12, "#206595"), ("B", 0.12, "#ae5415")):
        for i, state in enumerate(STATES):
            rec = next(r for r in data if r["source"] == route and r["state"] == state)
            x = i + dx
            if rec["radius"] is not None:
                ax.vlines(x, 0, rec["radius"], lw=6, color=colour, alpha=0.25)
                ax.hlines(rec["radius"], x - 0.065, x + 0.065, lw=1, color=colour)
            ax.scatter(
                x,
                rec["distance"],
                marker="x" if rec["radius"] is None else "o",
                color=colour,
                s=40,
            )
    ax.legend(
        handles=[
            Line2D([], [], marker="o", color=c, linestyle="", label=l)
            for c, l in [("#206595", "A predicts B"), ("#ae5415", "B predicts A")]
        ],
        loc="upper left",
        frameon=False,
    )
    ax.set(
        title="Withheld complex coherence",
        ylabel="Distance from the disk centre",
        xlabel="Input preparation",
        xticks=range(5),
        xticklabels=labels,
        ylim=(-0.015, 0.47),
    )
    upper = witness.upper_bounds(rows)
    bx.bar(range(5), [float(upper[s]) for s in STATES], width=0.58, color="#315e72")
    bx.axhline(9.86, color="#ae5415", ls="--", label="Simultaneous repeat allowance")
    bx.legend(frameon=False, loc="upper left")
    bx.set(
        title="One state fitted to both routes",
        xlabel="Input preparation",
        ylabel="Smallest maximum error (repeat standard errors)",
        xticks=range(5),
        xticklabels=labels,
        ylim=(0, 16),
    )
    figure.savefig(path, dpi=160)
    plt.close(figure)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path(__file__).with_name("closure.png"))
    draw(p.parse_args().out)
