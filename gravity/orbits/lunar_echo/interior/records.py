"""Compare identical 2025 Apache Point reflector differences for every material model."""

import csv
import hashlib
import json
from fractions import Fraction
from math import hypot
from pathlib import Path
from statistics import median

from simulator.evidence import Reading, Score, paired_report, rms

from .. import normal_points as n
from ..records import paired_night_difference, stats
from ..rotation import archive

HERE = Path(__file__).parent
DATA = HERE / "data"
PRIMARY = ("rigid", "mantle", "core", "both", "de421")
CONTROLS = ("instant-tide", "pressure-only", "seismic-shell", "refined")


def fresh_points(directory):
    with (directory / "observations.csv").open() as f:
        return [
            n.Point(
                r["utc"],
                int(r["target"]),
                Fraction(r["roundtrip_s"]),
                Fraction(r["error_ps"]) if r["error_ps"] else None,
                float(r["pressure_hpa"]),
                float(r["temperature_c"]),
                int(r["humidity_pct"]),
            )
            for r in csv.DictReader(f)
        ]


def read_predictions(directory):
    def load(name, seal, key):
        p = directory / name
        expected = json.loads((directory / seal).read_text())[key]
        if hashlib.sha256(p.read_bytes()).hexdigest() != expected:
            raise ValueError(f"{name} does not match its frozen digest")
        with p.open() as f:
            rows = list(csv.DictReader(f))
            index = {(r["utc"], int(r["target"])): r for r in rows}
            if len(index) != len(rows):
                raise ValueError("Duplicated forecast epoch/target")
            return index

    forecasts = load("forecasts.csv", "freeze.json", "forecasts_sha256")
    controls = load("controls.csv", "control_freeze.json", "controls.csv")
    if forecasts.keys() != controls.keys():
        raise ValueError("Different observing epochs in controls")
    return {k: {**v, **controls[k]} for k, v in forecasts.items()}


def reduce(points, index):
    rows = [index[p.utc, p.target] for p in points]
    brackets = list(n.brackets(points))
    members = [points[i] for i, *_ in brackets]
    absolute, differential, residuals = {}, {}, {}
    for model in (
        *PRIMARY,
        *CONTROLS,
        *(v + "_refined" for v in PRIMARY[:-1]),
        "both_grail_plus_se",
    ):
        err = [
            float((Fraction(r[model]) - p.time_s) * n.C / 2)
            for r, p in zip(rows, points)
        ]
        residuals[model] = e = [
            err[i] - (1 - w) * err[a] - w * err[b] for i, a, b, w in brackets
        ]
        absolute[model] = stats(points, err)
        differential[model] = stats(members, e)
    readings = []
    for i, a, b, w in brackets:
        y = float((points[i].time_s - points[a].time_s) * n.C / 2) - w * float(
            (points[b].time_s - points[a].time_s) * n.C / 2
        )
        sigmas = [points[j].error_ps for j in (i, a, b)]
        se = None
        if None not in sigmas:
            se = (
                hypot(
                    float(sigmas[0]), (1 - w) * float(sigmas[1]), w * float(sigmas[2])
                )
                * n.M_PER_PS
            )
        readings.append(
            Reading(f"{points[i].utc} {n.TARGETS[points[i].target]}", y, se)
        )

    def difference(a, b):
        return rms(x - y for x, y in zip(residuals[a], residuals[b]))

    paired = {
        a + " minus " + b: paired_night_difference(members, residuals[a], residuals[b])
        for a, b in (
            ("mantle", "rigid"),
            ("core", "rigid"),
            ("both", "core"),
            ("both", "mantle"),
            ("both", "de421"),
            ("both", "pressure-only"),
            ("both", "instant-tide"),
            ("seismic-shell", "both"),
        )
    }
    signs = {
        n.TARGETS[k]: {
            v: stats(
                [p for p in members if p.target == k],
                [e for p, e in zip(members, residuals[v]) if p.target == k],
            )
            for v in PRIMARY
        }
        for k in sorted({p.target for p in members})
    }
    formal = [r.standard_error for r in readings if r.standard_error is not None]
    summary = {
        "absolute": absolute,
        "contrast": differential,
        "by_reflector": signs,
        "paired": paired,
        "step_halving_rms_m": {v: difference(v, v + "_refined") for v in PRIMARY[:-1]},
        "refit_halving_rms_m": difference("both", "refined"),
        "grail_plus_se_fixed_state_rms_m": difference("both", "both_grail_plus_se"),
        "known_bracket_errors": len(formal),
        "median_known_bracket_error_m": median(formal),
    }
    return readings, residuals, summary


def report(directory=DATA):
    from gravity.orbits.mercury.orbit import field_ppn

    if field_ppn() != (1, 1):
        raise ValueError(
            "Reintegrate the orbit and rotation at the new field coefficients"
        )
    index = read_predictions(directory)
    fresh = fresh_points(directory)
    old = [p for p in n.read() if p.utc >= n.SPLIT] + archive.observations()
    if {(p.utc, p.target) for p in (*fresh, *old)} != index.keys():
        raise ValueError("Observations and forecasts have different coverage")
    obs, errors, summary = reduce(fresh, index)
    combined = summary["contrast"]["both"]
    score = Score(
        [r.value + d for r, d in zip(obs, errors["both"])],
        combined["equal_night_rms_m"] <= 0.10,
        {
            "equal_night_rms_m": combined["equal_night_rms_m"],
            "per_bracket_rms_m": combined["rms_m"],
            "jpl_equal_night_rms_m": summary["contrast"]["de421"]["equal_night_rms_m"],
        },
    )
    out = paired_report(
        "lunar-interior-rotation",
        "NASA CDDIS Apache Point 2025 CRD2, GRAIL GL0660B and JPL DE421",
        "Predict 2025 same-night reflector differences to 0.10 m equal-night RMS.",
        "GR with identical deformable mantle, fluid core and two-leg optics",
        "one-way equivalent m",
        obs,
        score,
        score,
        family="Lunar rotation and two-way light time",
    )
    out.update(summary)
    out["uncertainty_and_orientation_controls"] = json.loads(
        (directory / "uncertainty.json").read_text()
    )
    out["signed_errors_m"] = {k: errors[k] for k in (*PRIMARY, *CONTROLS)}
    out["both_minus_de421_m"] = [a - b for a, b in zip(errors["both"], errors["de421"])]
    out["diagnostic"] = {
        year: reduce(
            [p for p in old if (p.utc < "2021") == (year == "2019–2020")], index
        )[2]["contrast"]
        for year in ("2019–2020", "2021–January 2024")
    }
    return out
