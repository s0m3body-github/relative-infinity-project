"""Re-estimate the anomalous synodic range amplitude on the later Apache Point echoes."""

import argparse
import csv
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import erfa
import numpy as np
from astropy.time import Time

from gravity.orbits.lunar_echo import normal_points, records

from .records import LUNAR_RANGE_GAIN, lunar_prediction


def amplitudes():
    points = normal_points.read()
    held = [
        (p, r)
        for p, r in zip(points, records.read_times(points), strict=True)
        if p.utc >= normal_points.SPLIT
    ]
    with (normal_points.HERE / "data/orbit_partials.csv").open() as src:
        partials = list(csv.DictReader(src))
    if [(p.utc, str(p.target)) for p, _ in held] != [
        (x["utc"], x["reflector"]) for x in partials
    ]:
        raise ValueError("Mismatched lunar orbit sensitivities")
    times = Time([p.utc for p, _ in held], scale="utc").tt
    centuries = ((times.jd1 - 2451545.0) + times.jd2) / 36525.0
    angle = erfa.fad03(centuries)
    nights = [p.utc[:10] for p, _ in held]
    count = Counter(nights)
    w = 1 / np.sqrt([count[day] for day in nights])
    _, month = np.unique([d[:7] for d in nights], return_inverse=True)
    sine = np.sin(angle)
    cosine = np.cos(angle)
    targets = np.array([p.target for p, _ in held])
    orbit = np.array(
        [
            [
                float(val)
                for key, val in r.items()
                if key.endswith(("_per_km", "_per_km_day"))
            ]
            for r in partials
        ]
    )
    if orbit.shape != (len(held), 6):
        raise ValueError("Expected the six initial orbital coordinates")
    design = np.column_stack(
        [
            orbit,
            times.jd - np.mean(times.jd),
            sine,
            *(targets == t for t in np.unique(targets)),
        ]
    )
    X = w[:, None] * design
    u, s, _ = np.linalg.svd(X / np.linalg.norm(X, axis=0), full_matrices=False)
    basis = u[:, s > s[0] * 1e-12]

    def proj(a):
        return a - basis @ (basis.T @ a)

    q = proj(w * cosine)
    norm = q @ q
    _, leading, allowance = lunar_prediction()
    gain = LUNAR_RANGE_GAIN
    prediction = gain * leading
    minimum_prediction = prediction - abs(gain) * allowance
    results = {
        "normal_points": len(held),
        "nights": len(count),
        "months": int(max(month)) + 1,
        "nuisance_rank": basis.shape[1],
        "reflectors": sorted({int(i) for i in targets}),
        "template_rms_after_controls": float(np.sqrt(norm / (w @ w))),
        "scalar_amplitude_m": float(prediction),
    }
    for key in ("de421_s", "degree4_s"):
        y = np.array(
            [
                float((p.time_s - Fraction(r[key])) * normal_points.C / 2)
                for p, r in held
            ]
        )
        yp = proj(w * y)
        slope = (q @ yp) / norm
        error = yp - slope * q
        contributions = np.bincount(month, weights=q * error / norm)
        m = len(contributions)
        # The absolute weighted sum supplies a lower bound for any maximum single-reading error
        # after these linear nuisance corrections, for the fixed 104.664 m prediction.
        results[key] = {
            "observed_minus_baseline_amplitude_m": float(slope),
            "month_cluster_se_m": float(
                np.linalg.norm(contributions) * np.sqrt(m / (m - 1))
            ),
            "frozen_scalar_min_max_error_m": float(
                abs(float(prediction) - slope) * norm / np.sum(np.abs(w * q))
            ),
            "allowed_scalar_min_max_error_m": float(
                max(0, float(minimum_prediction) - slope) * norm / np.sum(np.abs(w * q))
            ),
            "unit_injection_recovery_m": float(
                q @ proj(w * (y + cosine)) / norm - slope
            ),
        }
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(amplitudes(), indent=2, allow_nan=False) + "\n")
