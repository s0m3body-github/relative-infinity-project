"""Measured readings, paired scores and a shared comparison record."""

import csv
from math import sqrt
from statistics import mean
from typing import NamedTuple


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def rms(residuals):
    return sqrt(mean(x * x for x in residuals))


class Reading(NamedTuple):
    setting: str
    value: float
    standard_error: float | None = None


class Score(NamedTuple):
    predictions: list
    passed: bool
    metrics: dict


def paired_report(
    case,
    source,
    criterion,
    theory,
    unit,
    observations,
    hajduch,
    reference,
    *,
    family=None,
    limit_senses=None,
):
    """Require both prediction vectors to match every record, including unresolved predictions."""
    points = []
    for (setting, observed, observed_se), h, s in zip(
        observations, hajduch.predictions, reference.predictions, strict=True
    ):
        points.append(
            {
                "setting": setting,
                "observed": observed,
                "observed_se": observed_se,
                "hajduch": h,
                "standard": s,
                "hajduch_minus_observed": None if h is None else h - observed,
                "standard_minus_observed": None if s is None else s - observed,
                "hajduch_minus_standard": None if h is None or s is None else h - s,
            }
        )

    def summary(key, fn):
        values = [p[key] for p in points]
        return fn(values) if values and None not in values else None

    if limit_senses is None:
        h_rms = summary("hajduch_minus_observed", rms)
        s_rms = summary("standard_minus_observed", rms)
    else:
        # Distances to censored endpoints have signs, but the measured
        # observable supplies no point estimate for a prediction error.
        for point, sense in zip(points, limit_senses, strict=True):
            if sense not in ("lower", "upper"):
                raise ValueError("An observed limit must be lower or upper.")
            point["observed_limit"] = sense
        h_rms = s_rms = None
    observed_rms = rms(p["observed"] for p in points)

    def percent(value):
        return (
            None if value is None or observed_rms == 0 else 100 * value / observed_rms
        )

    return {
        "case": case,
        "criterion": criterion,
        "source": source,
        "status": "PASS" if hajduch.passed else "GAP",
        "metrics": hajduch.metrics,
        "standard": {
            "theory": theory,
            "family": family or theory,
            "status": "PASS" if reference.passed else "GAP",
            "metrics": reference.metrics,
        },
        "comparison": {
            "unit": unit,
            "observed_rms": observed_rms,
            "hajduch_error_pct": percent(h_rms),
            "standard_error_pct": percent(s_rms),
            "model_distance_pct": percent(summary("hajduch_minus_standard", rms)),
            "hajduch_rmse": h_rms,
            "standard_rmse": s_rms,
            "rmse_hajduch_minus_standard": (
                None if h_rms is None or s_rms is None else h_rms - s_rms
            ),
            "max_abs_model_difference": summary(
                "hajduch_minus_standard", lambda v: max(map(abs, v))
            ),
            "points": points,
        },
    }
