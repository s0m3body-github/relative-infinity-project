"""Replay all withheld calibrated APOLLO clock times against two propagated endpoints."""

import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction
from math import fsum, hypot, sqrt
from statistics import mean, median, stdev

from simulator.evidence import Reading, Score, paired_report, rms

from . import normal_points as np


def stats(points, residuals):
    nights = defaultdict(list)
    for r, e in zip(points, residuals, strict=True):
        nights[r.utc[:10]].append(e)
    return {
        "n": len(points),
        "nights": len(nights),
        "mean_m": mean(residuals),
        "rms_m": rms(residuals),
        "equal_night_rms_m": mean(
            mean(x * x for x in group) for group in nights.values()
        )
        ** 0.5,
        "night_mean_rms_m": rms(mean(group) for group in nights.values()),
        "median_m": median(residuals),
    }


def read_times(points):
    with (np.HERE / "data/forecast.csv").open() as stream:
        index = {(r["utc"], int(r["reflector"])): r for r in csv.DictReader(stream)}
    if len(index) != len(points):
        raise ValueError("Forecast epochs must match the full station archive")
    return [index[r.utc, r.target] for r in points]


def paired_night_difference(points, a, b):
    """Paired differences in mean square with equal night weight and whole month clusters."""
    nights = defaultdict(list)
    for row, h, d in zip(points, a, b, strict=True):
        nights[row.utc[:10]].append(h * h - d * d)
    daily = {day: mean(vals) for day, vals in nights.items()}
    difference = mean(daily.values())
    sums = defaultdict(float)
    for day, val in daily.items():
        sums[day[:7]] += val - difference
    months = len(sums)
    se = sqrt(months / (months - 1) * sum(s * s for s in sums.values())) / len(daily)
    return {
        "mean_square_difference_m2": difference,
        "night_SE_m2": stdev(daily.values()) / sqrt(len(daily)),
        "month_cluster_SE_m2": se,
        "months": months,
    }


def propagated_errors(points):
    with (np.HERE / "data/orbit_partials.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    covariances = json.loads((np.HERE / "data/orbit_covariance.json").read_text())
    if [(p.utc, str(p.target)) for p in points] != [
        (r["utc"], r["reflector"]) for r in rows
    ]:
        raise ValueError(
            "Orbit sensitivity epochs must match the withheld measurements"
        )
    values = {key: [] for key in covariances}
    for r in rows:
        d = [float(v) for key, v in r.items() if key not in ("utc", "reflector")]
        for key, m in covariances.items():
            vals = (
                a * b * c
                for a, row in zip(d, m, strict=True)
                for b, c in zip(d, row, strict=True)
            )
            values[key].append(sqrt(fsum(vals)))
    return values


def report(shape="degree4_s"):
    from gravity.orbits.mercury.orbit import field_ppn

    if shape not in ("degree4_s", "quadrupole_s"):
        raise ValueError("Select the degree-four or quadrupole measurement case")
    if field_ppn() != (1, 1):
        raise ValueError(
            "Reintegrate the lunar orbit and the light legs for the changed coefficients"
        )
    all_points = np.read()
    rows = read_times(all_points)
    held = [(r, p) for r, p in zip(all_points, rows, strict=True) if r.utc >= np.SPLIT]
    points = [r for r, _ in held]
    readings, differences, control, model, observed_s, forecast_s = (
        [],
        [],
        [],
        [],
        [],
        [],
    )
    for r, p in held:
        ref, calc = Fraction(p["de421_s"]), Fraction(p[shape])
        # Use the independent historical clock forecast as the numerical origin for the large absolute range.
        value = float((r.time_s - ref) * np.C / 2)
        readings.append(
            Reading(
                f"{r.utc} {np.TARGETS[r.target]}",
                value,
                hypot(float(r.error_ps), np.systematic_ps(r.utc)) * np.M_PER_PS,
            )
        )
        model.append(float((calc - ref) * np.C / 2))
        differences.append(float((calc - r.time_s) * np.C / 2))
        control.append(-value)
        observed_s.append(float(r.time_s))
        forecast_s.append(float(calc))
    s, base = stats(points, differences), stats(points, control)
    benchmark = base["equal_night_rms_m"]

    def score():
        return Score(
            list(model),
            s["equal_night_rms_m"] <= benchmark,
            dict(**s, de421_equal_night_rms_m=benchmark),
        )

    case = "lunar-echo-forecast" if shape == "degree4_s" else "lunar-echo-quadrupole"
    out = paired_report(
        case,
        "https://doi.org/10.5281/zenodo.7818557",
        "Fit the six initial coordinates and one constant range bias on pre-2019 nights. "
        "The forecast must match or improve on the historical DE421 orbit in equal-night RMS with identical optics.",
        "Matched weak-field GR many-body orbit, station clock and two light legs",
        "one-way equivalent m relative to DE421",
        readings,
        score(),
        score(),
        family="Earth–Moon dynamics",
    )
    for p, r, actual, estimate in zip(
        out["comparison"]["points"], points, observed_s, forecast_s, strict=True
    ):
        p.update(
            station_roundtrip_s=actual,
            hajduch_roundtrip_s=estimate,
            standard_roundtrip_s=estimate,
            published_time_error_ps=float(r.error_ps),
            hardware_systematic_ps=np.systematic_ps(r.utc),
        )
    contrasts = {}
    for name, errors in [("propagated", differences), ("DE421", control)]:
        paired = np.bracketed(points, errors)
        members = [r for r, _ in paired]
        values = [e for _, e in paired]
        contrasts[name] = dict(
            **stats(members, values),
            by_reflector={
                np.TARGETS[k]: stats(
                    [r for r, e in paired if r.target == k],
                    [e for r, e in paired if r.target == k],
                )
                for k in sorted({r.target for r in members})
            },
        )
    by_night = defaultdict(set)
    for r in points:
        by_night[r.utc[:10]].add(r.target)
    out.update(
        historical_orbit=base,
        bracketed_by_apollo15=contrasts,
        training_count=len(all_points) - len(held),
        training_nights=len({r.utc[:10] for r in all_points if r.utc < np.SPLIT}),
        multi_reflector_nights=sum(len(v) > 1 for v in by_night.values()),
        heldout_reflector_counts=dict(Counter(np.TARGETS[r.target] for r in points)),
        median_heldout_reported_uncertainty_m=median(
            r.standard_error for r in readings
        ),
        periods={
            tag: stats(
                [r for r, e in zip(points, differences) if lo <= r.utc < hi],
                [e for r, e in zip(points, differences) if lo <= r.utc < hi],
            )
            for tag, lo, hi in [
                ("2019_before_detector_change", "2019", "2019-08-21"),
                ("2019_after_detector_change", "2019-08-21", "2020"),
                ("2020", "2020", "2021"),
            ]
        },
    )
    early_nights = defaultdict(list)
    for r, p in zip(all_points, rows, strict=True):
        if r.utc < np.SPLIT:
            early_nights[r.utc[:10]].append(
                float((Fraction(p["de421_s"]) - r.time_s) * np.C / 2)
            )
    bias = -mean(mean(group) for group in early_nights.values())
    out["historical_orbit_early_bias_m"] = bias
    out["bias_corrected_historical_orbit"] = stats(points, [x + bias for x in control])
    out["paired_with_historical_orbit"] = paired_night_difference(
        points, differences, control
    )
    individual = [r.standard_error for r in readings]
    out["bracketed_median_formal_SE_m_independent_parent_points"] = median(
        hypot(individual[i], (1 - w) * individual[a], w * individual[b])
        for i, a, b, w in np.brackets(points)
    )
    by_target = {}
    for k in sorted({r.target for r in points}):
        subset = [(r, e) for r, e in zip(points, differences) if r.target == k]
        by_target[np.TARGETS[k]] = stats([r for r, e in subset], [e for r, e in subset])
    out["by_reflector"] = by_target
    if shape == "degree4_s":
        out["fixed_initial_state_numerical_replays"] = json.loads(
            (np.HERE / "data/numerical_checks.json").read_text()
        )
        out["force_and_integration_sensitivity"] = {}
        for key in rows[0]:
            if key.endswith("_s"):
                err = [float((Fraction(p[key]) - r.time_s) * np.C / 2) for r, p in held]
                diff = [x - y for x, y in zip(err, differences, strict=True)]
                out["force_and_integration_sensitivity"][key] = dict(
                    **stats(points, err),
                    difference_from_primary_rms_m=rms(diff),
                    difference_from_primary_max_abs_m=max(map(abs, diff)),
                )
        errors = propagated_errors(points)
        out["conditional_orbit_fit_SE_m"] = {
            k: {"min": min(v), "median": median(v), "max": max(v)}
            for k, v in errors.items()
        }
        for p, night, month in zip(
            out["comparison"]["points"],
            errors["night"],
            errors["calendar_month"],
            strict=True,
        ):
            p.update(orbit_fit_SE_night_m=night, orbit_fit_SE_month_m=month)
    return out
