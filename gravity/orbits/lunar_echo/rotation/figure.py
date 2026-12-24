"""Signed one-way equivalent range error by reflector and observing date."""

import argparse
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
from fractions import Fraction

import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from .. import normal_points as n
from . import archive, records


def draw(out):
    pairs = [p for p in records.inputs() if p[0].utc >= n.SPLIT]
    points = [p for p, _ in pairs]
    fig, axes = plt.subplots(2, 1, figsize=(10, 6.6), sharex=True, layout="constrained")
    colors = ["#145e8b", "#c34231", "#008363", "#915392"]
    for ax, key, scale, title in zip(
        axes, ("rigid_s", "de421_s"), (1, 100), ("Rigid Moon", "JPL DE421")
    ):
        diff = [
            float((Fraction(c[key]) - p.time_s) * n.C / 2) * scale for p, c in pairs
        ]
        values = n.bracketed(points, diff)
        for k, color in zip((0, 1, 2, 4), colors):
            selected = [
                (datetime.fromisoformat(p.utc[:19]), x)
                for p, x in values
                if p.target == k
            ]
            ax.scatter(
                *zip(*selected),
                s=13,
                color=color,
                alpha=0.72,
                label=n.TARGETS[k],
                linewidths=0,
            )
        ax.axhline(0, color="#444", lw=0.8)
        ax.axvline(datetime(2021, 1, 1), color="#777", ls="--", lw=1)
        ax.set_ylabel(f"{title}\nerror ({('m' if scale == 1 else 'cm')})")
        ax.grid(axis="y", alpha=0.2)
    axes[0].legend(
        ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.22), frameon=False
    )
    axes[1].xaxis.set_major_locator(mdates.YearLocator())
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    axes[1].set_xlabel("UTC transmit date  •  frozen forecast begins January 2021")
    fig.suptitle(
        "Lunar reflector minus interpolated Apollo 15 range", fontsize=16, x=0.5
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=archive.HERE / "reflectors.png")
    draw(parser.parse_args().out)
