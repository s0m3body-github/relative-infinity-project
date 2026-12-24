"""The velocities responsible for the two recorded clocks during the end of collapse."""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def figure(directory, output):
    with (directory / "pulses.csv").open() as fp:
        rows = [r for r in csv.DictReader(fp) if int(r["surface_tick"]) >= 182000]
    with (directory / "refinement.csv").open() as fp:
        finest = max(csv.DictReader(fp), key=lambda r: int(r["cells_per_infall_speed"]))
    crossing = (
        float(finest["crossing_tick_low"]) + float(finest["crossing_tick_high"])
    ) / 2000
    fig, (bands, clocks) = plt.subplots(1, 2, figsize=(10.5, 4.0), layout="constrained")
    teal, purple = "#14776f", "#76548c"
    phase = np.linspace(0, 1, 401)
    for rail, color, label in (
        (1, teal, "Outward in empty space at zero phase"),
        (-1, purple, "Inward in empty space at zero phase"),
    ):
        bands.plot(
            phase,
            (rail - 1 / np.sqrt(0.9)) * np.cos(np.pi * phase),
            color=color,
            label=label,
            lw=2.2,
        )
    bands.axhline(0, color="#485058", lw=0.8)
    bands.set(
        xlim=(0, 1),
        xlabel="Phase change per site (units of π)",
        ylabel="Outward radial speed (units of c)",
        title=r"Both channels at $0.90\,R_s$",
    )
    bands.legend(frameon=False, fontsize=8, loc="upper left")
    for key, color, label in (
        ("ordinary_arrival_tick", teal, "Ordinary / GR"),
        ("staggered_arrival_same_zero_tick", purple, "Alternating phase"),
    ):
        finite = [r for r in rows if r[key + "_low"]]
        clocks.plot(
            [int(r["surface_tick"]) / 1000 for r in finite],
            [(float(r[key + "_low"]) + float(r[key + "_high"])) / 2000 for r in finite],
            marker="o",
            ms=3.5,
            color=color,
            label=label,
            lw=1.6,
        )
    clocks.axvline(
        crossing,
        color="#777",
        ls="--",
        lw=1,
        label=r"Surface crosses $R_s$",
    )
    clocks.set(
        xlabel="Emitter reading (thousand ticks)",
        ylabel="Receiver reading (thousand ticks)",
        title=r"One receiver clock at $100\,R_s$",
    )
    clocks.legend(frameon=False, fontsize=8, loc="center left")
    for ax in (bands, clocks):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.17)
    fig.savefig(output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    figure(a.directory, a.output)
