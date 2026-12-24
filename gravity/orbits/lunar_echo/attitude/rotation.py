"""Retrospective transfer of the combined calibration to the rigid model's sample."""

import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path

from simulator.evidence import Score, paired_report
from .. import normal_points as n
from ..records import stats
from ..rotation import records as old

DATA = Path(__file__).parent / "data"
FIT = "db3447d64529dbfe18caa3dad4d8d59d3c65d60efe74d14527cc7b0be967c56d"
FORECAST = "3a9b3970d6fe8681ba61746172814f418c460db7a56b7fd3dc86a9dd9b4a6044"


def calibration():
    for name, digest in (("combined.json", FIT), ("rotation.csv", FORECAST)):
        if hashlib.sha256((DATA / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed lunar input {name}")
    fit = json.loads((DATA / "combined.json").read_bytes())
    return dict(
        training_points=fit["training_points"],
        last_training=fit["last_training"],
        calibration_sha256=FIT,
        forecast_sha256=FORECAST,
        retrospective=True,
    )


def report():
    from gravity.orbits.mercury.orbit import field_ppn

    if field_ppn() != (1, 1):
        raise ValueError("Reintegrate the coupled trajectory")
    frozen = calibration()
    sample = [(p, r) for p, r in old.inputs() if p.utc >= "2021"]
    points = [p for p, _ in sample]
    with (DATA / "rotation.csv").open() as stream:
        table = list(csv.DictReader(stream))
    if [(p.utc, p.target) for p in points] != [
        (r["utc"], int(r["target"])) for r in table
    ]:
        raise ValueError("Forecast epochs or reflectors changed")
    anchors = list(n.brackets(points))
    members = [points[i] for i, *_ in anchors]
    measured, _, reference, _ = old.errors(sample)

    def errors(key):
        x = [
            float((Fraction(r[key]) - p.time_s) * n.C / 2)
            for r, p in zip(table, points, strict=True)
        ]
        return [x[i] - (1 - w) * x[a] - w * x[b] for i, a, b, w in anchors]

    primary, fine = errors("nominal_s"), errors("fine_s")
    metrics = stats(members, primary)
    score = Score(
        [r.value + d for r, d in zip(measured, primary, strict=True)],
        metrics["equal_night_rms_m"] <= old.LIMIT,
        metrics,
    )
    result = paired_report(
        "lunar-combined-rotation",
        "NASA CDDIS Apache Point CRD2 releases, ILRS EDC monthly files and POLAC OAPO0624; DE421 geophysics.",
        "Predict same-night reflector differences in the 2021–18 January 2024 interval to at most 0.10 m equal-night RMS.",
        "Historical JPL DE421 integrated lunar orbit and mantle/core orientation",
        "one-way equivalent m",
        measured,
        score,
        reference,
        family="Lunar rotation and two-way light time",
    )
    result.update(
        calibration=frozen,
        fine=stats(members, fine),
        refinement=stats(members, [a - b for a, b in zip(primary, fine, strict=True)]),
    )
    return result
