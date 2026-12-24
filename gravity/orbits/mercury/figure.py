"""Plot signed range residuals at the 813 published reception dates."""

import argparse
import csv
from datetime import datetime
from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np


def plot(source, output):
    with source.open() as f:
        rows = list(csv.DictReader(f))
    dates = np.array([datetime.fromisoformat(r["utc"]) for r in rows])
    fit = np.array([r["split"] == "fit" for r in rows])
    fig, axes = plt.subplots(3, 1, figsize=(9.4, 6.9), sharex=True, constrained_layout=True)
    panels = [
        ("hajduch", "Hajduch smooth exterior and GR with the same planetary forces", "m", 1),
        ("linear_clock", "Original linear clock rule with its own fitted initial orbit", "km", .001),
        ("de440s", "JPL DE440, which used MESSENGER data", "m", 1),
    ]
    for ax, (model, label, units, scale) in zip(axes, panels):
        y = scale*np.array([float(r[model+"_minus_observed_m"]) for r in rows])
        ax.axhline(0, color="0.5", lw=.65)
        ax.axvline(datetime(2014, 1, 1), color="0.55", ls="--", lw=.85)
        ax.scatter(dates[fit], y[fit], s=6, c="#176984", linewidths=0)
        ax.scatter(dates[~fit], y[~fit], s=8, c="#ad4318", linewidths=0)
        ax.set_title(label, fontsize=11, loc="left")
        ax.set_ylabel(f"Residual ({units})")
        ax.spines[["top", "right"]].set_visible(False)
    axes[-1].xaxis.set_major_locator(mdates.MonthLocator(bymonth=[1, 7]))
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    axes[-1].set_xlabel("UTC reception date. Orange points fall after the initial-orbit calibration.")
    fig.suptitle("Mercury ranging from Earth   ·   predicted minus measured, one-way equivalent", fontsize=13)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    plot(args.source, args.output)
