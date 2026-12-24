"""Signed late forecasts using the archived early-only calibration."""

import csv
import json
from fractions import Fraction as Q
from math import cos, hypot, pi, sin, sqrt

from simulator.local import rotation

from .selection import HERE


def forecasts(finite):
    fits = json.loads((HERE / "results/early_fits.json").read_text())
    with (HERE / "traces.csv").open() as fp:
        late = [r for r in csv.DictReader(fp) if int(r["pulse_us"]) > 500]
    predictions, stats = [], {}
    for q, fit in fits.items():
        near = []
        a, b, c = fit["coefficients"]
        amp = hypot(b, c)
        f = Q(str(fit["frequency_khz"]))
        for row in (r for r in late if r["q"] == q):
            time = Q(row["pulse_us"]) / 1000
            turns = time * f
            angle = 2 * pi * float(turns)
            cosine, sine = cos(angle), sin(angle)
            # Membership and uncertainty propagation are fixed by the early calibration.
            if finite:
                co, si = map(float, rotation(turns, bits=24))
            else:
                co, si = cosine, sine
            predicted = a + b * co + c * si
            observed, se = float(row["population"]), float(row["figure_se"])
            predictions.append(
                (f"q={q}, {row['pulse_us']} µs", observed, se, predicted)
            )
            if b * cosine + c * sine >= amp * cos(pi / 6):
                jac = (1, cosine, sine, 2 * pi * float(time) * (c * cosine - b * sine))
                near.append((predicted - observed, se, jac))
        weights = [sum(col) for col in zip(*(r[2] for r in near), strict=True)]
        cal_var = sum(
            x * y * fit["covariance"][i][j]
            for i, x in enumerate(weights)
            for j, y in enumerate(weights)
        )
        se = sqrt(sum(r[1] ** 2 for r in near) + cal_var) / len(near)
        stats[q] = (sum(r[0] for r in near) / len(near), se)
    return predictions, stats
