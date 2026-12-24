"""Two forecasts of the same nineteen withheld spectroscopic velocities."""

import argparse
import csv
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt


def figure(source, out):
    with source.open() as fp:
        points = [r for r in csv.DictReader(fp) if r["split"] == "test"]
    dates = [datetime.fromisoformat(r["date"]) for r in points]
    fig, ax = plt.subplots(figsize=(8, 3.8), layout="constrained")
    for key, lbl, color, marker in (
        ("control_minus_measured", "Clock terms omitted", "#ac653c", "s"),
        ("exchange_minus_measured", "Exchange / GR", "#14776f", "o"),
    ):
        ax.errorbar(
            dates,
            [float(r[key]) for r in points],
            yerr=[float(r["sigma_km_s"]) for r in points],
            label=lbl,
            fmt=marker,
            ms=4,
            capsize=2,
            color=color,
            alpha=0.88,
        )
    ax.axhline(0, color="#4b5255", lw=0.9)
    ax.xaxis.set_major_locator(mdates.MonthLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%b"))
    ax.set(
        xlabel="2018 observation date",
        ylabel="Predicted − measured (km/s)",
        title="S2 spectroscopy after calibration through 2017",
    )
    ax.grid(axis="y", alpha=0.18)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, ncols=2, fontsize=9)
    fig.savefig(out, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    figure(a.source, a.out)
