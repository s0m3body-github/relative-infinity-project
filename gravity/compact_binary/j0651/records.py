"""Chronological forecasts of J0651 eclipse arrivals, with shared stellar and clock errors."""

import json
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction as Q
from itertools import product
from math import pi, sqrt
from pathlib import Path

from gravity.radiation.hajduch_binary import period_change
from gravity.rotating_source.virgo_phase.records import _solve as solve_covariance
from simulator.comparison import Reading, Score, paired_report, rows

DATA = Path(__file__).resolve().parent / "data"
DAY = 86400
DISPLAY_PERIOD = Q("765.2")
DISPLAY_DAY = Q("5652.598")
T_SUN = 4.925490947e-6
R_SUN_SECONDS = 695700000 / 299792458
M1, M2 = 0.26, 0.50
R1, R2 = 0.0371, 0.0142
MASS_PDOT_SD = 1.7e-12
THRESHOLD = {11: 19.67513757, 8: 15.50731306, 5: 11.07049769}


@dataclass(frozen=True)
class Eclipse:
    facility: str
    epoch: float
    seconds: float
    error: float


def timing(edition):
    result = []
    for r in rows(DATA / (edition + ".csv")):
        e = int(r["epoch"])
        digits = r["BJD_TDB_minus_2450000"]
        err = (
            int(r["uncertainty_last_digits"]) * DAY * 10 ** (-len(digits.split(".")[1]))
        )
        value = (Q(digits) - DISPLAY_DAY) * DAY - DISPLAY_PERIOD * e
        result.append(Eclipse(r["facility"], e, float(value), err))
    return result


def material_decay(period, m1=M1, m2=M2, r1=R1, r2=R2, spin=0):
    """Circular energy balance; mass, length and angular velocity in geometrized seconds."""
    masses = (m1 * T_SUN, m2 * T_SUN)
    total = sum(masses)
    reduced = masses[0] * masses[1] / total
    omega = 2 * pi / period
    separation = (total / omega**2) ** (1 / 3)
    luminosity = (32 / 5) * reduced**2 * separation**4 * omega**6
    binding_derivative = reduced * total / (2 * separation**2)
    inertia = 0.2 * (
        masses[0] * (r1 * R_SUN_SECONDS) ** 2 + masses[1] * (r2 * R_SUN_SECONDS) ** 2
    )
    feedback = 3 * spin * inertia / (reduced * separation**2)
    return (
        -1.5 * period * luminosity / (separation * binding_derivative * (1 - feedback))
    )


def calibrate(early, late, period):
    """Project out an affine ephemeris using only early measurements, in seconds."""
    weights = [1 / r.error**2 for r in early]
    weight = sum(weights)
    e0 = sum(w * r.epoch for w, r in zip(weights, early)) / weight
    baseline = sum(w * r.seconds for w, r in zip(weights, early)) / weight
    v = sum(w * (r.epoch - e0) ** 2 for w, r in zip(weights, early))
    slope = sum(w * (r.epoch - e0) * r.seconds for w, r in zip(weights, early)) / v

    def load(epoch):
        return [
            w * (1 / weight + (epoch - e0) * (r.epoch - e0) / v)
            for w, r in zip(weights, early)
        ]

    # Units of the curvature column are seconds per unit dP/dt.
    d = [
        period
        / 2
        * (r.epoch**2 - sum(w * s.epoch**2 for w, s in zip(load(r.epoch), early)))
        for r in late
    ]
    linear = [baseline + slope * (r.epoch - e0) for r in late]
    observed = [r.seconds - b for r, b in zip(late, linear)]
    cov = [
        [
            float(i == j) * a.error**2
            + 1 / weight
            + (a.epoch - e0) * (b.epoch - e0) / v
            for j, b in enumerate(late)
        ]
        for i, a in enumerate(late)
    ]
    return {
        "observed": observed,
        "linear": linear,
        "d": d,
        "cov": cov,
        "period_correction": slope,
        "period_sd": 1 / sqrt(v),
        "epoch_origin": e0,
    }


def evaluate(cal, decay, sigma):
    d = cal["d"]
    pred = [x * decay for x in d]
    cov = [
        [v + sigma * sigma * d[i] * d[j] for j, v in enumerate(row)]
        for i, row in enumerate(cal["cov"])
    ]
    residual = [p - y for p, y in zip(pred, cal["observed"])]
    solved = solve_covariance(cov, residual)
    chi = sum(x * y for x, y in zip(residual, solved))
    return {
        "predictions_s": pred,
        "residuals_s": residual,
        "covariance_s2": cov,
        "joint_square": chi,
        "threshold": THRESHOLD[len(d)],
        "pdot": decay,
        "pdot_sd": sigma,
    }


def stellar_sensitivity(period):
    at = material_decay(period)
    dm = [abs(at) * (0.04 / m - 0.04 / (3 * (M1 + M2))) for m in (M1, M2)]
    cases = [
        material_decay(period, m1, m2, r1, r2, spin)
        for m1, m2, r1, r2, spin in product(
            (M1 - 0.04, M1 + 0.04),
            (M2 - 0.04, M2 + 0.04),
            (R1 - 0.0012, R1 + 0.0012),
            (R2 - 0.001, R2 + 0.001),
            (0, 1),
        )
    ]
    max_total = M1 + M2 + 0.08
    min_separation = ((M1 + M2 - 0.08) * T_SUN / (2 * pi / period) ** 2) ** (1 / 3)
    feedback_cap = (
        0.6
        * max_total
        * ((R1 + 0.0012) ** 2 / (M2 - 0.04) + (R2 + 0.001) ** 2 / (M1 - 0.04))
        * R_SUN_SECONDS**2
        / min_separation**2
    )
    conservative_low = material_decay(period, M1 + 0.04, M2 + 0.04) / (1 - feedback_cap)
    return {
        "conservative_mass_radius_spin_pdot_interval": [
            conservative_low,
            material_decay(period, M1 - 0.04, M2 - 0.04),
        ],
        "mass_sd_anticorrelated_independent_correlated": [
            abs(dm[0] - dm[1]),
            sqrt(dm[0] ** 2 + dm[1] ** 2),
            sum(dm),
        ],
        "mass_radius_spin_box_pdot": [min(cases), max(cases)],
    }


def scenarios(cal, period):
    h = material_decay(period)
    hs = material_decay(period, spin=1)
    # Radius errors in synchronous spin-up enter jointly for the two stars. Keep their
    # adverse linear sum, then combine with the scaled published common mass error.
    # Report the full mass/radius/spin box alongside this nominal statistical convention.
    high_radius = abs(
        material_decay(period, r1=R1 + 0.0012, r2=R2 + 0.001, spin=1) - hs
    )
    sr = sqrt((MASS_PDOT_SD * (hs / h)) ** 2 + high_radius**2)
    return {
        name: evaluate(cal, p, sd)
        for name, p, sd in (
            ("point_masses", h, MASS_PDOT_SD),
            ("synchronous", hs, sr),
            ("constant_period", 0.0, 0.0),
            ("discovery_masses", material_decay(period, 0.25, 0.55), MASS_PDOT_SD),
        )
    }


def extended_calibration(period):
    data = [
        Eclipse(
            r["facility"],
            float(r["plot_days"]) * DAY / period,
            float(r["O_minus_C_s"]),
            float(r["stat_plus_digitization_s"]),
        )
        for r in rows(DATA / "thesis.csv")
    ]
    early = [r for r in data if r.epoch < 30000]
    late = [r for r in data if r.epoch * period / DAY > 500]
    if len(early) != 4 or len(late) != 8:
        raise ValueError("Unexpected overlap of historical and extended data")
    return late, calibrate(early, late, period)


def extended(period):
    late, cal = extended_calibration(period)
    return {
        "source": "https://whitedwarf.org/theses/hermes.pdf#page=113",
        "days": [r.epoch * period / DAY for r in late],
        "facilities": [r.facility for r in late],
        "observed_early_linear_s": cal["observed"],
        "plotted_O_minus_C_s": [r.seconds for r in late],
        "linear_s": cal["linear"],
        "stat_sd_s": [r.error for r in late],
        **scenarios(cal, period),
    }


def reduction(edition):
    data = timing(edition)
    early = [r for r in data if r.epoch < 30000]
    late = [r for r in data if r.epoch >= 30000]
    period = (
        float(DISPLAY_PERIOD)
        + calibrate(early, late, float(DISPLAY_PERIOD))["period_correction"]
    )
    cal = calibrate(early, late, period)
    return early, late, period, cal, scenarios(cal, period)


def report():
    early, late, period, cal, models = reduction("journal")
    h = models["point_masses"]
    # Independent finite root enclosure for the conventional chirp formula.
    pr = Q(str(period))
    low, high = period_change(pr / DAY, 0, Q("0.26"), Q("0.50"), "1e-22")
    standard = evaluate(cal, float((low + high) / 2), MASS_PDOT_SD)

    def score(data):
        return Score(
            data["predictions_s"],
            data["joint_square"] <= data["threshold"],
            {"joint_square": data["joint_square"], "threshold": data["threshold"]},
        )

    readings = [
        Reading(f"{r.facility}, E={r.epoch}", obs, r.error)
        for r, obs in zip(late, cal["observed"])
    ]
    result = paired_report(
        "j0651-eclipse-arrivals",
        "https://doi.org/10.1088/2041-8205/757/2/L21",
        "Eleven later eclipse arrivals within their joint 95% prediction region, including shared early timing and stellar mass uncertainty.",
        "Circular point-mass gravitational quadrupole with identical masses and early timing",
        "s relative to early linear ephemeris",
        readings,
        score(h),
        score(standard),
        family="General relativity",
    )

    def bjd(e, lin, change):
        return f"{2450000 + float(DISPLAY_DAY) + (float(DISPLAY_PERIOD) * e + lin + change) / DAY:.9f}"

    weights = solve_covariance(cal["cov"], cal["d"])
    norm = sum(a * b for a, b in zip(weights, cal["d"]))
    best = sum(a * b for a, b in zip(weights, cal["observed"])) / norm
    only_mcd = calibrate(early, [r for r in late if r.facility == "McD"], period)
    cov = h["covariance_s2"]
    first, last = [
        next(i for i, row in enumerate(late) if row.epoch == epoch)
        for epoch in (39383, 39542)
    ]
    result["diagnostics"] = {
        "best_free_shared_pdot": best,
        "free_pdot_sd": norm**-0.5,
        "minimum_joint_square": evaluate(cal, best, 0.0)["joint_square"],
        "McDonald_only": evaluate(only_mcd, h["pdot"], MASS_PDOT_SD),
        "Gemini_minus_nearby_McDonald_residual_s": h["residuals_s"][last]
        - h["residuals_s"][first],
        "differential_sd_s": sqrt(
            cov[last][last] + cov[first][first] - 2 * cov[first][last]
        ),
    }
    result.update(
        controls=[r.epoch for r in early],
        targets=[r.epoch for r in late],
        early_linear_period_s=period,
        period_sd_s=cal["period_sd"],
        absolute_BJD_TDB=[
            bjd(r.epoch, b, z)
            for r, b, z in zip(late, cal["linear"], h["predictions_s"])
        ],
        observed_BJD_TDB=[
            str(Decimal(2450000) + Decimal(r["BJD_TDB_minus_2450000"]))
            for r in rows(DATA / "journal.csv")[4:]
        ],
        proper_motion_pdot_cap=5e-16,
        model_records=models,
        stellar_sensitivity=stellar_sensitivity(period),
        preprint={k: v["joint_square"] for k, v in reduction("preprint")[4].items()},
        extension=extended(period),
    )
    return result


if __name__ == "__main__":
    case = report()
    print(json.dumps({"preparation": "ideal", "cases": [case]}, indent=2, allow_nan=False))
    raise SystemExit(int(case["status"] != "PASS"))
