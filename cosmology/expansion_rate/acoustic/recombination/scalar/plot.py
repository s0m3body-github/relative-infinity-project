"""Plot the calibrated history and the independent ALMA reading."""

import argparse
import json
from math import expm1
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator

from . import dynamics, records


def plot(output):
    with (records.HERE / "forecast.json").open() as stream:
        archive = json.load(stream)
    trial, errors = archive["high_rate"], archive["external_errors"]
    points = dynamics.history(trial["beta"], dynamics.Background(), steps=1024)
    fig, (time, radio) = plt.subplots(
        1,
        2,
        figsize=(9.4, 3.55),
        gridspec_kw={"width_ratios": [1.65, 1]},
        layout="constrained",
    )
    blue, rust = "#1e6178", "#a24632"
    z1 = [1 + expm1(-p.log_a) for p in points]
    time.plot(z1, [100 * expm1(p.log_mass) for p in points], color=blue, lw=2.4)
    time.errorbar(
        [1 + trial["z_visibility"]],
        [100 * (trial["q_vis"] - 1)],
        yerr=100 * errors["q_vis"],
        fmt="o",
        color=blue,
        capsize=3,
    )
    for z, label in (
        (trial["half_release_z"], "Half returned"),
        (dynamics.ABSORBER_Z, "Methanol"),
    ):
        p = dynamics.at_redshift(points, z, trial["beta"])
        x, y = 1 + z, 100 * expm1(p.log_mass)
        time.scatter(x, y, color=blue, s=22)
        time.annotate(
            label,
            (x, y),
            xytext=(3, 10),
            textcoords="offset points",
            fontsize=9,
            ha="center",
        )
    time.set(
        xscale="log",
        xlim=(1800, 1),
        ylim=(-0.12, 6.6),
        xlabel="1 + redshift   (today = 1)",
        ylabel="Electron rest-energy excess (%)",
        title="Rest energy after recombination",
    )
    time.set_xticks([1000, 100, 10, 1], labels=["1000", "100", "10", "1"])
    radio.errorbar(
        [0],
        [trial["absorber_log_q"] * 1e7],
        yerr=[errors["absorber_log_q"] * 1e7],
        fmt="o",
        color=blue,
        capsize=7,
    )
    radio.errorbar(
        [1], [records.SLOPE], yerr=[records.SLOPE_SE], fmt="o", color=rust, capsize=7
    )
    radio.set_yscale("symlog", linthresh=3)
    radio.set(
        xlim=(-0.48, 1.48),
        ylim=(-5, 75000),
        title="At redshift 0.886",
        ylabel="Velocity slope on Kμ (units of 10⁻⁷)",
    )
    radio.set_xticks([0, 1], labels=["Galaxy-calibrated\nreservoir", "Measured\nALMA"])
    ticks = [-3, 0, 10, 100, 1000, 10000]
    radio.yaxis.set_major_locator(FixedLocator(ticks))
    radio.set_yticklabels(["−3", "0", "10", "100", "1,000", "10,000"])
    for ax in (time, radio):
        ax.axhline(0, color="0.45", lw=0.8)
        ax.grid(axis="y", alpha=0.15)
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(output, dpi=185, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("output", type=Path)
    plot(ap.parse_args().output)
