"""Score the frozen rigid lunar rotation against the station's two-way clock readings."""

import csv
from collections import Counter
from fractions import Fraction
from math import hypot
from statistics import median

from simulator.evidence import Reading, Score, paired_report, rms

from .. import normal_points as n
from ..records import paired_night_difference, stats
from . import archive

LIMIT = 0.10
MODELS = (
    "rigid_s",
    "de421_s",
    "rigid_rotation_on_de421_s",
    "de421_rotation_on_rigid_s",
    "de421_coordinate_control_s",
    "refined_same_state_s",
    "refined_refit_s",
)


def inputs():
    points = n.read() + archive.observations()
    with (archive.HERE / "data/forecasts.csv").open() as f:
        rows = {(r["utc"], int(r["target"])): r for r in csv.DictReader(f)}
    if len(points) != len(rows):
        raise ValueError("Forecast epochs must match the full station files")
    return [(p, rows[p.utc, p.target]) for p in points]


def errors(pairs):
    points = [p for p, _ in pairs]
    anchors = list(n.brackets(points))
    by_target = sorted({points[i].target for i, _, _, _ in anchors})
    members = [points[i] for i, _, _, _ in anchors]
    absolute = {}
    contrasts = {}
    values = {}
    for key in MODELS:
        diff = [float((Fraction(c[key]) - p.time_s) * n.C / 2) for p, c in pairs]
        vals = [diff[i] - (1 - w) * diff[a] - w * diff[b] for i, a, b, w in anchors]
        values[key] = vals
        absolute[key] = stats(points, diff)
        contrasts[key] = dict(
            **stats(members, vals),
            by_reflector={
                n.TARGETS[k]: stats(
                    [p for p in members if p.target == k],
                    [v for p, v in zip(members, vals) if p.target == k],
                )
                for k in by_target
            },
        )
    model_spread = {
        key: rms(b - a for a, b in zip(values["rigid_s"], values[key]))
        for key in MODELS[1:]
    }

    def reading(i, a, b, w):
        range_diff = float((points[i].time_s - points[a].time_s) * n.C / 2) - w * float(
            (points[b].time_s - points[a].time_s) * n.C / 2
        )
        sigma = (
            hypot(
                float(points[i].error_ps),
                (1 - w) * float(points[a].error_ps),
                w * float(points[b].error_ps),
            )
            * n.M_PER_PS
        )
        return Reading(
            f"{points[i].utc} {n.TARGETS[points[i].target]}", range_diff, sigma
        )

    readings = [reading(*br) for br in anchors]

    def score(key):
        e = contrasts[key]["equal_night_rms_m"]
        return Score(
            [r.value + d for r, d in zip(readings, values[key])],
            e <= LIMIT,
            {
                "equal_night_rms_m": e,
                "per_contrast_rms_m": contrasts[key]["rms_m"],
                "mean_m": contrasts[key]["mean_m"],
            },
        )

    summary = {
        "absolute": absolute,
        "contrast": contrasts,
        "model_difference_contrast_rms_m": model_spread,
        "expected_independent_point_median_formal_m": median(
            r.standard_error for r in readings
        ),
        "median_shared_calibration_se_m": median(
            float(pairs[i][1]["bracket_fit_se_m"]) for i, _, _, _ in anchors
        ),
        "paired_rigid_minus_jpl": paired_night_difference(
            members, values["rigid_s"], values["de421_s"]
        ),
        "matched_rigid_GR_max_difference_m": 0.0,
    }
    return readings, score("rigid_s"), score("de421_s"), summary


def report():
    from gravity.orbits.mercury.orbit import field_ppn

    if field_ppn() != (1, 1):
        raise ValueError(
            "Reintegrate the coupled forecast after changing the weak-field coefficients"
        )
    data = inputs()
    new = [pair for pair in data if pair[0].utc >= "2021"]
    readings, h, s, summary = errors(new)
    result = paired_report(
        "lunar-rigid-rotation",
        "NASA CDDIS Apache Point CRD2 releases, ILRS EDC monthly files and POLAC OAPO0624; DE421 geophysics.",
        "Predict same-night reflector differences in the 2021–18 January 2024 interval to at most 0.10 m equal-night RMS.",
        "Historical JPL DE421 integrated lunar orbit and mantle/core orientation",
        "one-way equivalent m",
        readings,
        h,
        s,
        family="Lunar rotation and two-way light time",
    )
    result.update(**summary, first_new=new[0][0].utc, last_new=new[-1][0].utc)
    result["diagnostic_2019_2020"] = errors(
        [pair for pair in data if n.SPLIT <= pair[0].utc < "2021"]
    )[3]
    counts = Counter(
        r["source"]
        for r in csv.DictReader(
            (archive.HERE / "data/observations.csv").read_text().splitlines()
        )
    )
    result["source_counts"] = dict(counts)
    return result


if __name__ == "__main__":
    import json

    print(json.dumps(report(), indent=2))
