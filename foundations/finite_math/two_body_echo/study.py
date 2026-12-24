"""Reproduce the finite representations and their comparisons with published records."""

import argparse
import json
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path

from . import echo, gradiometer, optics, radial, records, tides


def outward(interval, places=12):
    scale = 10**places
    return {
        "digits_after_decimal": places,
        "lower_integer": floor(interval[0] * scale),
        "upper_integer": ceil(interval[1] * scale),
    }


def report():
    width = F(1, 10**15)
    profiles = [[(1, F(1, 6)), (4, F(5, 6))], [(2, F(2, 3)), (8, F(1, 3))]]
    left, right = [radial.summarize(p, width) for p in profiles]
    gain = echo.curvature_echo(2, 1, -F(1, 4), width)
    tolerance = F(1, 10**6)
    h_bits = ceil(1 / (tolerance / 256) + F(1, 2)).bit_length()
    log8_hi = radial.log_bounds(8, width)[1]
    j_bits = ceil(2 * log8_hi / (tolerance / 4) + F(1, 2)).bit_length()
    series = {
        "echo_per_mass_at_half_spacing": outward(gain),
        "profile_pair": [
            {
                "mass": str(b.mass),
                "central_potential": str(b.centre),
                "log_moment": outward(b.log_radius),
                "binding": str(b.binding),
                "mass_inside_3": str(radial.enclosed_mass(p, 3)),
            }
            for p, b in zip(profiles, [left, right], strict=True)
        ],
        "shape_integer_bits_example": [h_bits, h_bits, j_bits],
        "gold_mass_hypothetical_echo_seconds": float(
            sum(gain)
            / 2
            * F(str(records.G))
            * (records.M_SOURCE + records.M_TEST)
            / 10**6
            / 299792458**3
        ),
    }
    length, q = F(3), F(1, 270)
    series["constant_tide_GR_benchmark"] = {
        "initial_proper_separation": str(length),
        "tide_per_length_squared": str(q),
        "linear_light_length": str(2 * length + tides.tidal_echo([0, length], [q], [])),
        "exact_light_length": outward(tides.de_sitter_echo(length, q, width)),
        "nonlinear_remainder_upper_bound": str(
            F(8, 5) * q * q * length**5 / (1 - 2 * q * length**2)
        ),
    }
    return {
        "echo": series,
        "gold": records.experiment(),
        "lead": dict(
            **gradiometer.prediction(),
            uniform_spatial_bound_E=float(gradiometer.spatial_bound()),
            half_phase_nodes=gradiometer.prediction(512),
            measured=records.gradient_trace()["comparison"]["points"][0]
        ),
        "eclipse": optics.eclipse_records(),
    }


def figure(result, filename):
    from matplotlib import pyplot as plt
    import numpy as np

    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "savefig.dpi": 180,
        }
    )
    fig = plt.figure(figsize=(10.5, 5.1), layout="constrained")
    axes = fig.add_gridspec(2, 2, width_ratios=[1.6, 1], height_ratios=[1.7, 1])
    top = fig.add_subplot(axes[0, 0])
    bottom = fig.add_subplot(axes[1, 0], sharex=top)
    right = fig.add_subplot(axes[:, 1])
    gold = result["gold"]
    x = np.array(gold["distance_mm"])
    y = np.array(gold["force_fn"])
    for ax in (top, bottom):
        ax.axvspan(2.62, 3.025, color="#e7e9e9", zorder=0)
        ax.axvspan(5.425, 5.83, color="#e7e9e9", zorder=0)
        ax.set_xlim(2.62, 5.83)
    for name, color, label, style in [
        ("affine", "#97908d", "linear in distance", ":"),
        ("inverse_square", "#23676e", "inverse square", "-"),
        ("finite", "#c55a2d", "four harmonics", "--"),
    ]:
        pred = np.array(gold[name + "_curve_fn"])
        top.plot(x, pred, style, color=color, lw=1.6, label=label)
        bottom.plot(x, pred - y, style, color=color, lw=1.4)
    top.scatter(x, y, s=10, color="#292e33", zorder=5, label="published bins")
    top.tick_params(labelbottom=False)
    top.set_ylabel("Force (fN)")
    top.set_title("Gold spheres", loc="left", fontweight="bold")
    top.legend(frameon=False, fontsize=8, ncol=2)
    bottom.axhline(0, color="#586069", lw=0.7)
    bottom.set_xlabel("Centre separation (mm)")
    bottom.set_ylabel("Predicted − measured\n(fN)")
    lead = result["lead"]
    obs = lead["measured"]
    right.axvline(0, color="#999", lw=0.8)
    right.errorbar(
        obs["observed"] * 1000,
        3,
        xerr=2 * obs["observed_se"] * 1000,
        fmt="o",
        ms=6,
        capsize=4,
        color="#292e33",
    )
    for v, row, c in [
        (lead["leading_E"], 2, "#c55a2d"),
        (lead["full_E"], 1, "#23676e"),
        (0, 0, "#97908d"),
    ]:
        right.plot(1000 * v, row, "D", color=c, ms=5)
    right.set_yticks(
        [3, 2, 1, 0],
        [
            "Measured\n(2σ budget)",
            "Leading finite\nbaseline term",
            "Six proof-mass\npositions",
            "Point\ndetector",
        ],
    )
    right.set_ylim(-0.6, 3.65)
    right.set_xlim(-4.9, 0.45)
    right.set_title("Moving lead pendulum", loc="left", fontweight="bold")
    right.set_xlabel("Sum of gravity gradients (mE)")
    fig.savefig(filename, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Output directory")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    result = report()
    (args.out / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    if args.plot:
        figure(result, args.out / "source_records.png")


if __name__ == "__main__":
    main()
