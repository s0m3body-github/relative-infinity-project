"""Plot the measured R1 guard rises and predict the paired response after shutoff."""

import argparse
from math import exp, expm1
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

from .west import report


def draw(output):
    audit = report()
    points = audit["points"]
    times = list(points)
    blue, orange = "#195780", "#a24619"
    fig, (raw, paired) = plt.subplots(1, 2, figsize=(9.2, 3.9), constrained_layout=True)
    for ax in (raw, paired):
        ax.axvline(30, color="#666666", lw=1, ls=":")
        ax.set_xlabel("Time since heating began (s)")
        ax.set_xticks([8, 12, 16, 20, 24, 28, 32])
        ax.set_xlim(6.7, 33.3)
        ax.yaxis.set_major_locator(MaxNLocator(6))
        ax.grid(axis="y", alpha=0.2)
        ax.spines[["right", "top"]].set_visible(False)
    laser = [float(p["laser_rise_ratio"]) for p in points.values()]
    heater = [
        v * float(1 - p["excess_share_of_laser_rise"])
        for v, p in zip(laser, points.values())
    ]
    raw.plot(times, laser, "s-", ms=4, c=blue, label="Laser")
    raw.plot(times, heater, "o--", ms=4, c=orange, label="Electrical heater")
    raw.set_ylabel("Guard rise / 28 s laser rise")
    raw.set_ylim(0, 1.4)
    raw.legend(frameon=False, loc="upper left")
    raw.set_title("Two heating runs")
    measured = [float(p["observed"]) for p in points.values()]
    low, high = [], []
    for t, p in points.items():
        lo, hi = p["reading_interval"] if t != audit["anchor_s"] else (1, 1)
        low.append(float(p["observed"] - lo))
        high.append(float(hi - p["observed"]))
    b = float(audit["cooling_rate_per_s"])
    stop = audit["stop_s"]
    grid = [i / 10 for i in range(80, 321)]
    profile = [
        exp(-b * max(t - stop, 0))
        * expm1(-b * min(t, stop))
        / expm1(-b * audit["anchor_s"])
        for t in grid
    ]
    paired.plot(grid, profile, c=orange, label="Cooling prediction")
    paired.errorbar(
        times,
        measured,
        yerr=[low, high],
        fmt="o",
        ms=4,
        c=blue,
        capsize=3,
        label="Laser minus heater",
    )
    paired.set_ylabel("Paired rise / 28 s paired rise")
    paired.set_ylim(0, 1.2)
    paired.set_title("Subtraction of the heater reading")
    paired.legend(frameon=False, loc="upper left")
    fig.savefig(output, dpi=180, metadata={"Software": "Relative Infinity Project"})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    draw(parser.parse_args().output)
