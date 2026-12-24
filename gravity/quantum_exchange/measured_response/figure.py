"""Make the four-panel comparison from pointwise analysis outputs."""

import argparse
import csv
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt

from .analyse import read


def draw(laboratory, gravity, output):
    with laboratory.open() as stream:
        data = list(csv.DictReader(stream))
    with gravity.open() as stream:
        later = [r for r in csv.DictReader(stream) if r["part"] == "later"]
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.0), layout="constrained")
    blue, orange, grey = "#176789", "#ab541e", "#484c4d"
    ax = axes[0, 0]
    for name, color, label in [
        ("plate", blue, "From mechanical reading"),
        ("voltage_squared", orange, "From squared voltage"),
    ]:
        rows = [
            r for r in data if r["model"] == name and r["calibration"] == "train_-1"
        ]
        x = [int(r["setting"]) for r in rows]
        ax.plot(x, [float(r["predicted"]) for r in rows], color=color, label=label)
    ax.scatter(
        x,
        [float(r["observed"]) for r in rows],
        color=grey,
        s=13,
        label="Cavity measurement",
    )
    ax.set(
        title="Membrane · positive biases withheld",
        xlabel="Gate bias (V)",
        ylabel="Microwave frequency shift (MHz)",
    )
    beam = read("beams.csv")
    dist = {r["run"]: int(r["distance_mm"]) for r in beam}
    for ax, unit, models, ylabel, title in [
        (
            axes[0, 1],
            "ppb",
            [("line", "Extended line"), ("point", "Point mass")],
            "Velocity ratio (parts per billion)",
            "Beams · amplitude beyond 59 mm",
        ),
        (
            axes[1, 0],
            "deg",
            [("line", "Resonant quarter-cycle"), ("fixed_phase", "Phase from 59 mm")],
            "Detector phase (degrees)",
            "Beams · phase beyond 59 mm",
        ),
    ]:
        for (name, label), color in zip(models, [blue, orange]):
            rows = sorted(
                (
                    r
                    for r in data
                    if r["model"] == name
                    and r["unit"] == unit
                    and r["calibration"] == "near_6"
                ),
                key=lambda r: dist[r["setting"]],
            )
            x = [dist[r["setting"]] for r in rows]
            ax.plot(x, [float(r["predicted"]) for r in rows], color=color, label=label)
        ax.scatter(
            x,
            [float(r["observed"]) for r in rows],
            color=grey,
            s=15,
            label="Measurement",
        )
        ax.set(title=title, xlabel="Beam-center separation (mm)", ylabel=ylabel)
    ax = axes[1, 1]
    times = [datetime.fromisoformat(r["archive_hour"]) for r in later]
    ax.plot(
        times,
        [float(r["sensor"]) for r in later],
        color=grey,
        lw=1,
        label="Processed sensor, hourly",
    )
    ax.plot(
        times,
        [float(r["rigid_prediction"]) for r in later],
        color=blue,
        lw=1.3,
        label="Sun–Moon prediction",
    )
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    ax.xaxis.set_major_locator(mdates.DayLocator(interval=3))
    ax.set(
        title="Glasgow · dates withheld from calibration",
        xlabel="2019, archive clock",
        ylabel="Change in local gravity (µGal)",
    )
    for ax in axes.flat:
        ax.legend(frameon=False, fontsize=8)
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", alpha=0.15)
    fig.savefig(output, dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("laboratory", "gravity", "output"):
        p.add_argument(arg, type=Path)
    args = p.parse_args()
    draw(args.laboratory, args.gravity, args.output)
