"""Reproduce the directional radiation, shell clock, stellar calibrations and joint bound."""

import argparse
import json
from fractions import Fraction as F
from math import cos, pi, sin
from pathlib import Path

from simulator.comparison import rows
from .. import shell
from ..kick import response
from ..study import stored
from . import exchange, junction, optical, records


def study():
    early, late = (junction.clock(t) for t in (False, True))
    old = {}
    for k in (0, 1):
        a, b = (response.solve(k, t)["echo"] for t in (False, True))
        old[str(k)] = b - a
    return {
        "coasting_source_rank": exchange.source_rank(),
        "weak_quadrupole_coefficient_G_over_c5": exchange.quadrupole_coefficient(),
        "settled_to_empty_echo": shell.equal_echo(None),
        "early": early,
        "late": late,
        "late_minus_early": late["echo"] - early["echo"],
        "previous_scalar_contrasts": old,
        "moving_layer_example": junction.layer(F(4, 5), 1, F(3, 5)),
        "optical_curvature_at_x_0_2_half_span_1_over_16": junction.optical_curvature(
            F(1, 5), F(1, 16)
        ),
        "power_multiplier_intervals": records.common_strength(),
        "records": [
            f()
            for f in (
                records.pulsar_report,
                records.eclipse_report,
                records.double_report,
                records.chime_report,
            )
        ],
    }


def plot(data, path):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update(
        {"font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False}
    )
    figure, (axis, vel) = plt.subplots(1, 2, figsize=(11.4, 4.1), layout="constrained")
    boxes = data["power_multiplier_intervals"]
    timing = data["records"][-1]
    band = timing["metrics"]
    lo, hi = timing["mass_with_alternative_stellar_grid"]["original_atmosphere"][
        "outer_decay_range"
    ]
    ranges = [
        (float(boxes[k][0].low), float(boxes[k][1].high)) for k in ("j0737", "j0348")
    ]
    ranges.append((band["observed_high"] / lo, band["observed_low"] / hi))
    labels = [
        "Double Pulsar\ntwo projected orbits",
        "J0348\n2013 optical mass",
        "J0348\nalternative stellar grid",
    ]
    for i, ((a, b), c) in enumerate(zip(ranges, ["#225b76", "#9a3828", "#a48649"])):
        y = 2 - i
        axis.plot([a, b], [y, y], color=c, lw=3)
        axis.plot([a, b], [y, y], "|", color=c, ms=12)
    axis.axvline(1, lw=1, ls="--", color="#50565a")
    axis.set(
        yticks=[2, 1, 0],
        yticklabels=labels,
        ylim=(-0.65, 2.65),
        xlabel="Multiplier of the derived quadrupole power",
    )
    axis.set_title("Radiation allowed by the timing", loc="left")
    axis.xaxis.set_major_locator(MaxNLocator(6))
    fit = timing["same_spectrum_velocity_controls"]["selected"]
    points = rows(optical.HERE / "velocities.csv")
    for selected, color, marker, label in (
        (True, "#225b76", "o", "25 selected spectra"),
        (False, "#ad8e75", "x", "9 excluded spectra"),
    ):
        subset = [
            r for r in points if (int(r["id"]) > 8 and int(r["id"]) != 15) == selected
        ]
        vel.errorbar(
            [float(r["phase"]) for r in subset],
            [float(r["wd"]) - float(r["comparison"]) for r in subset],
            yerr=[
                (float(r["wd_sd"]) ** 2 + float(r["comparison_sd"]) ** 2) ** 0.5
                for r in subset
            ],
            ls="none",
            marker=marker,
            ms=4,
            capsize=1,
            color=color,
            label=label,
        )
    phases = [i / 250 for i in range(251)]
    a = pi * 800 / (optical.DAYS * 86400)
    vel.plot(
        phases,
        [
            fit["zero_km_s"] - fit["semi_amplitude_km_s"] * cos(2 * pi * p) * sin(a) / a
            for p in phases
        ],
        color="#30383e",
        lw=1,
        label="Fit at 800 s exposure",
    )
    vel.set(
        xlabel="Orbital phase",
        ylabel="White dwarf minus comparison star (km/s)",
        xlim=(-0.01, 1.01),
    )
    vel.set_title("J0348 optical velocities", loc="left")
    vel.legend(frameon=False, fontsize=8, loc="lower center")
    figure.savefig(path, dpi=175, bbox_inches="tight")
    plt.close(figure)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/directional-stress"))
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    data = study()
    (args.out / "study.json").write_text(
        json.dumps(data, default=stored, indent=2) + "\n"
    )
    if args.plot:
        plot(data, args.out / "binary-calibrations.png")
