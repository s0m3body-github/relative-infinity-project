"""Score the sealed 2026 station forecasts and retain night and anchor dependence."""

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

HERE = Path(__file__).parent
DATA = HERE / "data"
NAMES = {"7045": "apache", "7845": "grasse"}


def csv_rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def report(station, directory=DATA):
    from gravity.orbits.mercury.orbit import field_ppn

    if field_ppn() != (1, 1):
        raise ValueError("Reintegrate trajectories at these field coefficients")
    seal = json.loads((directory / "freeze.json").read_text())
    for name, file in (
        ("protocol", HERE / "protocol.md"),
        ("control", HERE.parent / "interior/data/both.json"),
        *(
            (k, directory / (k + ".json"))
            for k in (
                "combined",
                "figure",
                "precession",
                "combined_reversed",
                "reversed",
                "archive",
            )
        ),
        *((k, directory / (k + ".csv")) for k in ("forecasts", "epochs")),
    ):
        if hashlib.sha256(file.read_bytes()).hexdigest() != seal[name]:
            raise ValueError(f"{name} differs from the frozen edition")
    obs = [
        r for r in csv_rows(directory / "observations.csv") if r["station"] == station
    ]
    forecast = [
        r for r in csv_rows(directory / "forecasts.csv") if r["station"] == station
    ]
    epochs = [r for r in csv_rows(directory / "epochs.csv") if r["station"] == station]
    if [{k: r[k] for k in e} for r, e in zip(obs, epochs, strict=True)] != epochs:
        raise ValueError("Metadata differ from the forecast")
    if [(r["utc"], r["target"]) for r in obs] != [
        (r["utc"], r["target"]) for r in forecast
    ]:
        raise ValueError("Unmatched forecast")
    points = [
        n.Point(
            r["utc"],
            int(r["target"]),
            Fraction(r["roundtrip_s"]),
            Fraction(r["error_ps"]) if r["error_ps"] else None,
            float(r["pressure_hpa"]),
            float(r["temperature_c"]),
            float(r["humidity_pct"]),
        )
        for r in obs
    ]
    triples = list(n.brackets(points))
    members = [points[i] for i, *_ in triples]

    def contrasts(values):
        return [
            float((values[i] - values[a]) * n.C / 2)
            - w * float((values[b] - values[a]) * n.C / 2)
            for i, a, b, w in triples
        ]

    measured = contrasts([p.time_s for p in points])
    readings = []
    anchor = []
    photon = []
    for y, (i, a, b, w) in zip(measured, triples):
        coef = (1.0, w - 1.0, -w)
        sig = [points[j].error_ps for j in (i, a, b)]
        formal = (
            None
            if None in sig
            else hypot(*(float(s) * c * n.M_PER_PS for s, c in zip(sig, coef)))
        )
        photon.append(
            hypot(
                *(
                    c
                    * n.M_PER_PS
                    * float(obs[j]["shot_rms_ps"])
                    / int(obs[j]["shots"]) ** 0.5
                    for c, j in zip(coef, (i, a, b))
                )
            )
        )
        anchor.append({"indices": [i, a, b], "weights": coef})
        readings.append(
            Reading(points[i].utc + " " + n.TARGETS[points[i].target], y, formal)
        )
    pred = {
        k: contrasts([Fraction(r[k]) for r in forecast])
        for k in forecast[0]
        if k not in ("station", "utc", "target")
    }
    errs = {k: [a - b for a, b in zip(series, measured)] for k, series in pred.items()}
    summary = {k: stats(members, s) for k, s in errs.items()}
    res = summary["combined"]["equal_night_rms_m"]
    score = Score(
        pred["combined"],
        res <= 0.10,
        {
            "equal_night_rms_m": res,
            "de421_equal_night_rms_m": summary["de421"]["equal_night_rms_m"],
        },
    )
    out = paired_report(
        "lunar-axis-" + NAMES[station],
        "NASA CDDIS monthly 2026 CRD2 station " + station,
        "Predict the 2026 reflector contrasts to 0.10 m equal-night RMS.",
        "GR with matched figure torque, rotation and optics",
        "one-way equivalent m",
        readings,
        score,
        score,
        family="Lunar rotation and two-way light time",
    )
    out.update(
        contrast=summary,
        returns=len(obs),
        observing_dates=len({p.utc[:10] for p in points}),
        signed_errors_m=errs,
        compared_to_control={
            k: paired_night_difference(members, errs[k], errs["control"])
            for k in (
                "figure",
                "precession",
                "combined",
                "reversed",
                "combined_reversed",
                "de421",
            )
        },
        combined_minus_de421=paired_night_difference(
            members, errs["combined"], errs["de421"]
        ),
        combined_minus_de421_m=[a - b for a, b in zip(errs["combined"], errs["de421"])],
        fine_step_rms_change_m=rms(
            a - b for a, b in zip(errs["combined"], errs["combined_fine"])
        ),
        formal_brackets=sum(r.standard_error is not None for r in readings),
        median_photon_only_bracket_m=median(photon),
        bracket_design=anchor,
        photon_only_bracket_m=photon,
    )
    return out


def apache():
    return report("7045")


def grasse():
    return report("7845")
