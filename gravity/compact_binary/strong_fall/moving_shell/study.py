"""Reproduce the two actions, the clock certificate and the M87 measurement reduction."""

import argparse
import json
from fractions import Fraction as F
from itertools import repeat
from math import ceil, floor
from pathlib import Path

from gravity.spherical_collapse.exterior.interval import I
from simulator.comparison import rows

from . import m87, shell


def stored(value):
    """Write exact rationals as strings and enclosures as outward decimal endpoints."""
    if isinstance(value, F):
        return str(value)
    if isinstance(value, I):
        scale = 10**17

        def decimal(k):
            units, fraction = divmod(abs(k), scale)
            sign = "-" if k < 0 else ""
            return f"{sign}{units}.{fraction:017d}"

        return [decimal(floor(value.low * scale)), decimal(ceil(value.high * scale))]
    raise TypeError(type(value))


def solve():
    original = shell.absolute_shell()
    fine = shell.equal_echo(None)
    budgets = {}
    for n in (1, 2, 4, 8, 16, 37, 38, 64):
        e = shell.equal_echo(n)
        budgets[n] = {"echo_per_empty": e, "maximum_further_change": e - fine}
    u = F(1, 1000)
    cases = {}
    for n in (1, 4, 8):
        current = shell.weak_mass_ratios(u, n)
        s = current["bare_compactness"]
        cases[n] = {
            k: (v - 1 + s / 2) / (s * s) for k, v in current.items() if isinstance(v, I)
        }
    return {
        "units": "G=c=1 except in the bare compactness expansion",
        "wave_occupation_constant": shell.WAVE,
        "guide_tension": shell.TENSION,
        "empty_clock_round_trip": 2 * I(shell.WAVE / shell.TENSION).sqrt(),
        "absolute_work": original,
        "absolute_coasting_at_three_fifths": shell.coasting_reading(
            original["work"], F(3, 5)
        ),
        "ratio_one_contact": shell.partition_shell((1,)),
        "ratio_eight_contacts": shell.partition_shell(tuple(repeat(F(1, 8), 8))),
        "one_clock_refinements": budgets,
        "lower_echo_per_empty": fine,
        "exact_series_one_terminal": {
            "echo_per_empty_at_36_decimal_tolerance": shell.series_echo(
                shell.TENSION, F(1, 10**36)
            ),
            "endpoint_flux_and_work": shell.series_contact(5, F(4, 5) ** 6, 1),
        },
        "least_difference_from_absolute_per_empty": fine - original["echo"],
        "required_equal_parts": {
            str(t): shell.required_parts(t)
            for t in (F(1, 1000), F(1, 10**6), F(1, 10**12))
        },
        "second_order_at_same_bare_compactness": {
            "absolute_load": u,
            "bare_compactness": shell.weak_mass_ratios(u, 1)["bare_compactness"],
            "coefficients_after_removing_unit_and_linear_terms": cases,
        },
        "shadow_excess": shell.shadow_band(F(1, 8), F(1, 1000)),
        "m87_displayed_posteriors": m87.inference(),
        "m87_2021_ring_transfer": m87.late_rings(),
    }


def figure(path):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import ScalarFormatter

    fig, (clock, sky) = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
    fine = shell.equal_echo(None)
    ns = range(1, 97)
    clock.loglog(
        ns,
        [float((shell.equal_echo(n) - fine).high) * 1e6 for n in ns],
        color="#176369",
    )
    clock.axhline(1, color="#52575d", linestyle="--", linewidth=1)
    clock.plot(
        38, float((shell.equal_echo(38) - fine).high) * 1e6, "o", color="#a54820"
    )
    clock.annotate(
        "38 contacts",
        (38, 1),
        xytext=(-64, -25),
        textcoords="offset points",
        arrowprops={"arrowstyle": "->", "lw": 0.8},
    )
    clock.set(
        xticks=[1, 4, 10, 38, 96],
        xlabel="Equal exterior resistance intervals",
        ylabel="Maximum further change (ppm of empty clock)",
        title="One clock inside a relaxed shell",
    )
    clock.xaxis.set_major_formatter(ScalarFormatter())
    profiles = rows(m87.HERE / "profiles.csv")

    def density(name):
        return m87.Density(
            [
                (float(p["theta_microas"]), float(p["density_per_microas"]))
                for p in profiles
                if p["profile"] == name
            ]
        )

    star, image = density("stellar"), density("combined")
    delta = [k / 5 for k in range(-65, 321)]
    sky.plot(
        delta,
        [100 * m87.ratio_cdf(star, image, d / 100) for d in delta],
        color="#222d45",
    )
    lo, hi = m87.inference()["combined"]["fractional_excess_quantiles"][::6]
    sky.axhspan(2.5, 97.5, color="#eceef2", zorder=-2)
    sky.plot([100 * lo, 100 * hi], [2.5, 97.5], "o", color="#222d45", markersize=3)
    sky.axvline(0, color="#6f576a", linestyle="--", label="Schwarzschild")
    band = shell.shadow_band(F(1, 8), F(1, 1000))
    sky.axvspan(
        100 * float(band.low),
        100 * float(band.high),
        color="#a54820",
        label="Clock-ratio law",
    )
    sky.set(
        xlabel="Inferred angular-size excess (%)",
        ylabel="Cumulative probability in displayed curves (%)",
        title="M87 2017/2018 and stellar calibration",
        ylim=(-2, 102),
    )
    sky.legend(loc="lower right", frameon=False)
    for ax in (clock, sky):
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--figure", type=Path)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(solve(), indent=2, default=stored) + "\n")
    if args.figure:
        args.figure.parent.mkdir(parents=True, exist_ok=True)
        figure(args.figure)


if __name__ == "__main__":
    main()
