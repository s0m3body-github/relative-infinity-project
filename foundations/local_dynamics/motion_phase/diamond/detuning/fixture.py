"""Compare the independently specified drive phase with the held-out optical readings."""

import csv
import json
from fractions import Fraction as Q
from math import cos, exp, pi, sin
from pathlib import Path
from statistics import mean

from simulator.local import rotation

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE / name).open(newline="") as f:
        return list(csv.DictReader(f))


def comparison(records):
    mse = mean((p - y) ** 2 for _, y, se, p, b, g in records)
    base = mean((b - y) ** 2 for _, y, se, p, b, g in records)
    return {"rms": mse**0.5, "control_rms": base**0.5}


def readings(case, reference=False):
    if case != "ramsey":
        return [
            (
                r["setting"],
                float(r["observed"]),
                None,
                float(r["transferred"]),
                float(r["control"]),
                "ensemble",
            )
            for r in read({"mirror": "mirror.csv", "phase": "rephased.csv"}[case])
        ]
    inputs = json.loads((HERE / "early.json").read_text())
    rows = read("vetter.csv")
    result = []
    for g, c in inputs.items():
        for r in [x for x in rows if x["protocol"] == g][50:]:
            t = Q(r["separation_us"])
            turns = 8 * t
            if reference:
                re, im = cos(2 * pi * float(turns)), sin(2 * pi * float(turns))
            else:
                re, im = map(float, rotation(turns, 24))
            baseline, ac, bs = c["coefficients"]
            pred = baseline + exp(-c["decay"] * float(t)) * (ac * re + bs * im)
            se = float(r["plotted_error"]) if r["plotted_error"] else None
            result.append(
                (
                    f"{g}, {float(t):g} µs",
                    float(r["displayed_fluorescence"]),
                    se,
                    pred,
                    c["early_level"],
                    g,
                )
            )
    return result
