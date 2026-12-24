"""Acceleration and optical-size forecasts with the clock and source parameters held fixed."""

import json
from fractions import Fraction as F
from functools import cache
from pathlib import Path

from foundations.finite_math.relative_infinity_exponential import exp_interval
from gravity.field_equations.hajduch import pi_bounds
from gravity.spherical_collapse.exterior.interval import I
from simulator.comparison import Reading, Score, paired_report, rows

from . import material

HERE = Path(__file__).parent
PI = I(*pi_bounds(10**32)[:2])
C = 299792458
G_UPPER = F("6.675e-11")
PULSAR_Q_MIN = 1900
DWARF_Q_MAX = 350
PERIOD_MAX = F(".003")
DENSITY_MAX = 10**15
AMBIENT_MAX = F("1e-5")
SGRA = HERE.parents[1] / "spherical_collapse/exchange/data/sgra.csv"


def moment_bounds(density=DENSITY_MAX, boundary=None):
    radius = I(C * PERIOD_MAX) / (2 * PI)
    inv = F(0) if boundary is None else 1 / F(boundary)
    if inv < 0 or inv * radius.high >= 1:
        raise ValueError("The boundary must be outside the model pulsar.")
    p = PULSAR_Q_MIN * (1 / radius - inv)
    rd = material.cube_root(I(3 * DWARF_Q_MAX * C**2 / (4 * G_UPPER * density)) / PI)
    w = material.white_dwarf_square(I(DWARF_Q_MAX), rd, I(AMBIENT_MAX))
    return p * p, w


def fall_floor(stages, density=DENSITY_MAX, boundary=None):
    if stages is not None and (type(stages) is not int or stages < 1):
        raise ValueError("Use a positive number of transfers.")
    inv = F(0) if boundary is None else 1 / F(boundary)
    p, w = moment_bounds(density, boundary)
    scale = F(0) if stages is None else F(1, 4 * stages**2)
    return (scale * (p - w) + (PULSAR_Q_MIN - DWARF_Q_MAX) * inv / 2) / (
        1 - scale * p - PULSAR_Q_MIN * inv / 2
    )


def escape_requirements(abs_limit_ppm, stages=1):
    """Necessary radius of the pulsar or active-density ceiling of the companion."""
    delta = F(abs_limit_ppm) / 10**6
    p, w = moment_bounds()
    scale = 4 * stages**2
    radius = PULSAR_Q_MIN / ((w + scale * delta) / (1 + delta)).sqrt()
    need = p * (1 + delta) - scale * delta - AMBIENT_MAX**2
    if need.low <= 0:
        return radius, I(0)
    a, b = F(51, 35), F(12, 5) * AMBIENT_MAX
    x = 2 * need / (b + (b * b + 4 * a * need).sqrt())
    density = 3 * C**2 * x * x * x / (4 * PI * G_UPPER * DWARF_Q_MAX**2)
    return radius, density


@cache
def shadow_excess(stages):
    if stages is None:
        _, lo, hi = exp_interval(F(1), F(1, 10**24))
        impact = 2 * I(lo, hi)
    else:
        if type(stages) is not int or stages < 1:
            raise ValueError("Use a positive number of transfers.")
        radius = 1 + (I(1) + F(1, 4 * stages**2)).sqrt()
        u = 1 / radius
        lower = material.rate_and_draw(u.high, stages)[0]
        upper = material.rate_and_draw(u.low, stages)[0]
        f = I(lower, upper)
        impact = radius / (f * f)
    return impact / (3 * I(3).sqrt()) - 1


def _timing_comparison(case, criterion, prediction, *, is_lower_bound):
    data = rows(HERE / "limits.csv")
    limits = [float(r["abs95_ppm"]) for r in data]

    def score(value):
        magnitude = abs(value)
        return Score(
            [magnitude] * len(data),
            all(magnitude <= k for k in limits),
            {
                (
                    "minimum_absolute_delta_ppm"
                    if is_lower_bound
                    else "absolute_delta_ppm"
                ): magnitude
            },
        )

    report = paired_report(
        case,
        "https://doi.org/10.1051/0004-6361/202452100",
        criterion,
        "Universal free fall in GR",
        "absolute differential acceleration, parts per million",
        [
            Reading(r["campaign"] + " " + r["model"], k)
            for r, k in zip(data, limits, strict=True)
        ],
        score(prediction),
        score(0.0),
        family="Strong equivalence principle",
        limit_senses=["upper"] * len(data),
    )
    for p, r in zip(report["comparison"]["points"], data, strict=True):
        p.update(
            signed_measurement_ppm=float(r["signed_center_ppm"]),
            signed_interval_ppm=[
                float(r["signed_low_ppm"]),
                float(r["signed_high_ppm"]),
            ],
            signed_interval_kind=r["signed_interval"],
            source=r["source"],
        )
        if is_lower_bound:
            p["hajduch_prediction_limit"] = "lower"
        else:
            p["hajduch_minus_signed_center_ppm"] = (
                prediction - p["signed_measurement_ppm"]
            )
            p["standard_minus_signed_center_ppm"] = -p["signed_measurement_ppm"]
    return report


def ratio_exchange():
    from .moving_shell.shell import equilibrium_response

    # The homogeneity identity holds for all relaxed profiles. Evaluate the same
    # force-to-inertia ratio on two different exact representatives of that class.
    inner = equilibrium_response((2, 5, 11), (F(4, 5), F(9, 10), F(19, 20)))
    outer = equilibrium_response((5,), (F(9, 10),))
    differential = (inner["charge_from_scale"] / inner["inertia"]) / (
        outer["charge_from_scale"] / outer["inertia"]
    ) - 1
    report = _timing_comparison(
        "j0337-ratio-exchange",
        "Ratio-only link work and a closed freely coasting relaxed body predict equal monopole acceleration. Compare the exact prediction with all three 95% limits, retaining both Nançay fits on the same arrivals.",
        float(10**6 * differential),
        is_lower_bound=False,
    )
    report["exact_stationary_witnesses"] = [
        {k: str(v) for k, v in w.items()} for w in (inner, outer)
    ]
    return report


def timing_report():
    report = _timing_comparison(
        "j0337-reciprocal-fall",
        "The smallest signed positive excess permitted by the stated mass, spin and white-dwarf concentration bounds must fit each 95% absolute limit under the published one-parameter timing reduction, with equivalent white-dwarf response.",
        float(fall_floor(1).low * 10**6),
        is_lower_bound=True,
    )
    report["lower_ppm_by_equal_transfers"] = {
        str(n): float(fall_floor(n).low * 10**6) for n in range(1, 7)
    }
    required = (1 + fall_floor(1)) / (1 + F("2.29e-6")) - 1
    report["minimum_differential_inertia_correction_PL3_ppm"] = float(
        required.low * 10**6
    )
    report["exact_universal_law_prediction_ppm"] = 0.0
    return report


def shadow_report():
    data = rows(SGRA)
    value = float(shadow_excess(None).low)

    def score(p):
        kept = sum(
            float(r["credible68_low"]) <= p <= float(r["credible68_high"]) for r in data
        )
        return Score(
            [p] * len(data), kept == len(data), {"priors_inside_68_percent": kept}
        )

    report = paired_report(
        "sgra-universal-clock-shadow",
        "https://doi.org/10.3847/2041-8213/ac6756",
        "Use each mass-to-distance prior's published 68% interval for the common image and a spherical absorbing interior.",
        "Nonspinning Schwarzschild critical curve",
        "fractional excess over Schwarzschild",
        [Reading(r["prior"], float(r["delta"])) for r in data],
        score(value),
        score(0.0),
        family="Spherical gravitational optics",
    )
    for p, r in zip(report["comparison"]["points"], data, strict=True):
        p.update(
            credible68_low=float(r["credible68_low"]),
            credible68_high=float(r["credible68_high"]),
        )
    intervals = [(F(r["credible68_low"]), F(r["credible68_high"])) for r in data]
    for r in rows(HERE / "shadow_variants.csv"):
        center = F(r["mean"])
        intervals.append((center - F(r["minus68"]), center + F(r["plus68"])))
    report["table_2_intervals"] = len(intervals)
    report["table_2_inclusions"] = {
        label: sum(lo <= pred.low and pred.high <= hi for lo, hi in intervals)
        for label, pred in (
            ("one_transfer", shadow_excess(1)),
            ("exponential", shadow_excess(None)),
            ("Schwarzschild", I(0)),
        )
    }
    report["original_one_transfer_excess"] = float(shadow_excess(1).low)
    return report


LUNAR_RANGE_GAIN = F("-2.94e10") / 10**13  # metres per reported ratio unit


def lunar_input():
    path = (
        HERE.parents[2] / "foundations/local_dynamics/contact_clock/data/lunar_fall.csv"
    )
    (datum,) = rows(path)
    return datum


def lunar_prediction():
    datum = lunar_input()
    difference = F(datum["earth_minus_moon_binding_fraction"])
    units = 10**13
    leading = material.binding_coefficient(F(1, 2)) * difference * units
    # Allow ten percent on the binding difference and both full rational remainders.
    error = abs(leading) / 10 + 2 * 64 * F(1, 10**7) ** 2 * units
    return datum, leading, error


def log_shell_response(load, radius):
    """Stationary wave and tension shell at unit exterior rate, in G=c=1 units."""
    x, radius = F(load), F(radius)
    if not 0 < x < F(1, 2) or radius <= 0:
        raise ValueError("Use a positive radius and the stable weak branch.")
    field = radius * x**2 / 2
    wave = radius * x / 2  # stationarity in x, with wave work J f²/R
    rim = wave - field      # stationarity in R, with rim work T R
    rest = field + wave + rim
    return {"rest": rest, "passive": 2 * wave, "inertial": rest}


def log_fall_contrast():
    # Both charges are at most quadratic in x and vanish at x=0. Equal ratios at
    # two distinct nonzero loads certify proportionality for every shell load.
    responses = [log_shell_response(x, 1) for x in (F(1, 8), F(1, 4))]
    first, second = [m["passive"] / m["inertial"] for m in responses]
    if first != second:
        raise ValueError("The load dependence requires individual internal structures.")
    return first - second


def lunar_report():
    return _lunar_report(False)


def lunar_log_report():
    return _lunar_report(True)


def _lunar_report(log_exchange):
    if log_exchange:
        datum, leading, error = lunar_input(), log_fall_contrast() * 10**13, F(0)
    else:
        datum, leading, error = lunar_prediction()
    observed = F(datum["earth_minus_moon_mg_over_mi_1e13"])
    sigma = F(datum["reported_sigma_1e13"])

    def score(p, pad):
        return Score(
            [float(p)],
            abs(p - observed) <= 2 * sigma + pad,
            {"signed_residual_1e13": float(p - observed)},
        )

    report = paired_report(
        "lunar-log-exchange" if log_exchange else "lunar-scalar-inertia",
        datum["source"],
        "The signed Earth-minus-Moon fall, allowing 10% on the binding contrast and the finite weak-load remainder, must meet the published two-error interval.",
        "Universal free fall in GR",
        "Earth minus Moon acceleration ratio, 1e-13",
        [Reading("17580 lunar laser normal points", float(observed), float(sigma))],
        score(leading, error),
        score(F(0), F(0)),
        family="Lunar laser ranging",
    )
    report["trial_interval_1e13"] = [float(leading - error), float(leading + error)]
    report["binding_coefficient"] = 0 if log_exchange else 8
    report["later_synodic_range_check"] = json.loads(
        (HERE / "results/lunar.json").read_text()
    )
    if log_exchange:
        report["binding_input"] = datum
        amplitude = float(LUNAR_RANGE_GAIN * leading)
        report["successor_synodic_range"] = {
            "predicted_amplitude_m": amplitude,
            "prediction_minus_measured_m": {
                key: amplitude - report["later_synodic_range_check"][key]["observed_minus_baseline_amplitude_m"]
                for key in ("de421_s", "degree4_s")
            },
        }
    return report
