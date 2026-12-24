"""Determine the stellar kernels without reading a binary orbital decay."""

import argparse
import csv
import json
from itertools import product
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .. import modes as barotropic
from .. import stellar
from . import interior, oscillations, response


def calibration(star, intervals=(24, 48, 96, 144)):
    static = interior.statics(star)
    rms = response.rms_time(1, static["inertia"], static["apsidal"])
    repeats = []
    for order in intervals:
        fluid = oscillations.modes(star, order)
        periods, weights = fluid["periods"], fluid["weights"]
        average = sqrt(weights @ periods**2)
        index = np.argmax(weights)
        repeats.append(
            dict(
                intervals=order,
                rms_dimensionless=average,
                mass_sum=float(weights.sum()),
                neutral_weight=fluid["neutral_weight"],
                minimum_frequency2=fluid["minimum_frequency2"],
                convective_mass=fluid["convective_mass"],
                principal_period_dimensionless=periods[index],
                principal_weight=weights[index],
                slow_share_over_500_native_s=weights[periods * star.t_dyn > 500].sum(),
                # Phase at specified dimensionless forcing, for refinement checks.
                transfer_0p4=[float(v) for v in polar(0.4, periods, weights)],
            )
        )
    if abs(average / rms - 1) > 0.006 or abs(static["mass_integral"] - 1) > 0.002:
        raise ArithmeticError(f"Static mass or mode sum failed {static}, {average/rms}")
    return dict(
        static=static,
        rms_dimensionless=rms,
        resolutions=repeats,
        periods=periods.tolist(),
        weights=(weights / weights.sum()).tolist(),
    )


def polar(angular, periods, weights):
    h = weights @ np.exp(-1j * angular * periods)
    return h.real, h.imag


def poly_control():
    profile = barotropic.background()

    def fluid(r):
        r = np.asarray(r)
        rho, derivative, sound = profile(r)
        return (
            rho,
            -derivative * sound / np.maximum(rho, 1e-20),
            sound + 1e-30,
            np.zeros_like(r),
        )

    star = interior.Interior(1, 1, fluid)
    # The analytic surface value of g is finite and r=1 has vanishing density.
    modes = oscillations.modes(star, 64)
    t, w = modes["periods"], modes["weights"]
    shape = stellar.polytrope(1.5)
    rms = response.rms_time(1, shape.inertia, shape.apsidal)
    if (
        abs((2 * pi / t[np.argmax(w)]) ** 2 - 2.11937295) > 2e-4
        or abs(np.sqrt(w @ t**2) / rms - 1) > 2e-5
    ):
        raise ArithmeticError(
            "Failed the independent self-gravitating fluid calibration"
        )
    return dict(
        static=dict(inertia=shape.inertia, apsidal=shape.apsidal),
        rms_dimensionless=rms,
        principal_weight=w.max(),
        periods=t.tolist(),
        weights=(w / w.sum()).tolist(),
    )


def published_modes(folder):
    with (folder / "burkart-he10.csv").open() as f:
        rows = list(csv.DictReader(f))
    freq = np.array([float(r["omega_over_dynamical"]) for r in rows])
    overlap = np.array([float(r["Q_abs"]) for r in rows])
    weights = np.array(
        [
            response.burkart_weight(q, v, 0.085)
            for q, v in zip(overlap, freq, strict=True)
        ]
    )
    time = 2 * pi * 26 / freq
    # Adopt 0.005 dex per plotted log coordinate, half a last digit in printed inertia.
    # In the tail bound t_dyn cancels between RMS and the longest printed period.
    large_freq = freq * 10**0.005
    weights_high = weights * 10**0.02 * 0.085 / 0.0845
    tail = response.max_slow_share(
        response.rms_time(1, 0.0845, 0.75), 2 * pi / large_freq[-1]
    )
    return dict(
        count=len(rows),
        total_first_500=weights.sum(),
        tail_upper=tail,
        all_g_upper=tail + weights_high.sum(),
        g1_weight=weights[0],
        last_period_s=time[-1],
        slow_first_500_at_538_s=weights[time >= 538].sum(),
        slow_first_500_at_702_s=weights[time >= 702].sum(),
        frequency_overlap_graphical_allowance_dex=0.005,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    track = np.genfromtxt(args.data / "corsico-track.csv", names=True, delimiter=",")
    order = np.argsort(track["temperature_K"])
    log_g = np.interp(10000, track["temperature_K"][order], track["log_g"][order])
    path = args.data / "corsico-1762.csv"
    star, branches = interior.corsico(path, track_logg=log_g)
    result = dict(
        track_log_g_at_10000=log_g,
        hydrogen_roots=branches,
        corsico=calibration(star),
        published=published_modes(args.data),
        secondary=poly_control(),
    )
    for name in (577, 581, 582):
        result[str(name)] = calibration(interior.mesa(args.data / f"mesa-{name}.csv"))
    scenarios = []
    for fraction, dex in product((0.01445, 0.01455), (-0.01, 0.01)):
        variant, roots = interior.corsico(path, fraction, dex, track_logg=log_g)
        s = interior.statics(variant)
        scenarios.append(
            dict(
                hydrogen_fraction=fraction,
                opposite_frequency_dex=dex,
                roots=roots,
                rms_dimensionless=response.rms_time(1, s["inertia"], s["apsidal"]),
                static=s,
            )
        )
    result["profile_sensitivity"] = scenarios
    (args.out / "kernels.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
