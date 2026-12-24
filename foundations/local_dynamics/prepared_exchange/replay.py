"""Run both prepared experiments with the simulator's delivered-energy update."""

from pathlib import Path

import numpy as np
from foundations.local_dynamics.phase_carrier.study import table, save
from . import cavity, loop


def run(out):
    out = Path(out)
    if out.resolve() == (cavity.HERE / "results").resolve():
        raise ValueError(
            "Choose a build directory so the original measurements comparison is preserved"
        )
    cavity.study(out)
    loop.analyse(out)
    comparisons = []
    for filename, keys, value in (
        ("cavity_predictions.csv", ("calibration", "ns"), "predicted"),
        ("blind_corridor.csv", ("model", "setting", "ns"), "predicted"),
        ("branch_predictions.csv", ("model", "branch", "turns"), "prediction"),
    ):
        old = table(cavity.HERE / "results" / filename)
        new = table(out / filename)
        deltas = []
        for a, b in zip(old, new, strict=True):
            assert all(a[k] == b[k] for k in (*keys, "observed"))
            delta = float(b[value]) - float(a[value])
            deltas.append(abs(delta))
            for key in ("standard", "minus_observed", "standard_minus_observed"):
                assert abs(float(a[key]) - float(b[key])) < 1e-8
        assert max(deltas) < 1e-8
        comparisons.append(
            dict(table=filename, points=len(old), max_prediction_change=max(deltas))
        )
    save(out / "shared_update_comparison.csv", comparisons)
    corridor = [
        r
        for r in table(out / "blind_corridor.csv")
        if r["model"] == "four settings" and abs(float(r["setting"]) - 0.47) < 0.0001
    ]
    turns = float(table(out / "four_setting_checks.csv")[0]["turns"])
    print(
        f"Cavity: {turns:.4f} turns, late central RMS {cavity.rms(np.array([float(r['minus_observed']) for r in corridor])):.5f}"
    )
    for r in table(out / "launches.csv"):
        if r["launch"] in ("nominal 4 MHz", "one seed population"):
            print(f"Loop {r['launch']}: Q1 population {float(r['Q1']):.5f}")
    for r in table(out / "branch_scores.csv"):
        if r["branch"] == "all" and r["model"] in (
            "nominal 4 MHz",
            "one seed population",
        ):
            print(f"Loop {r['model']}: energy RMS {float(r['rms']):.5f}")
    print(f"Signed residuals and comparison with the archived implementation in {out}")
