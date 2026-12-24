"""Predict two independent calcium-ion phase scans using three points from each."""

import csv
from math import cos, sin, pi
from pathlib import Path
from statistics import mean

DATA = Path(__file__).with_name("calcium_fig4b.csv")


def wrap(angle):
    return (angle + pi) % (2 * pi) - pi


def weights(nodes, target):
    # Cardinal trigonometric polynomials for the three observed phases.
    coeff = []
    for i, t in enumerate(nodes):
        a, b = [n for j, n in enumerate(nodes) if j != i]
        coeff.append(
            sin((target - a) / 2)
            * sin((target - b) / 2)
            / (sin((t - a) / 2) * sin((t - b) / 2))
        )
    return coeff


def forecasts():
    with DATA.open() as stream:
        measured = list(csv.DictReader(stream))
    out = []
    for run in ("delay", "transport"):
        rows = [r for r in measured if r["run"] == run]
        phases = [float(r["phase_rad"]) for r in rows]
        pop = [float(r["population"]) for r in rows]
        centre = min(phases, key=abs)
        delta = [wrap(t - centre) for t in phases]
        # Three calibration settings selected from phase positions alone.
        allowed = [i for i, d in enumerate(delta) if abs(d) >= pi / 3]
        ix = [
            min(allowed, key=lambda i: abs(wrap(delta[i] - a)))
            for a in (-pi / 3, pi / 3, pi)
        ]
        nodes = [phases[i] for i in ix]
        y = [pop[i] for i in ix]
        # Authors' conventional form 1/2 + b*cos(phi) + c*sin(phi).
        cc = sum(cos(t) ** 2 for t in nodes)
        ss = sum(sin(t) ** 2 for t in nodes)
        cs = sum(cos(t) * sin(t) for t in nodes)
        cy = sum(cos(t) * (v - 0.5) for t, v in zip(nodes, y))
        sy = sum(sin(t) * (v - 0.5) for t, v in zip(nodes, y))
        det = cc * ss - cs**2
        b, c = (ss * cy - cs * sy) / det, (cc * sy - cs * cy) / det
        for i, (r, t) in enumerate(zip(rows, phases)):
            w = weights(nodes, t)
            pred = sum(k * v for k, v in zip(w, y))
            ref = 0.5 + b * cos(t) + c * sin(t)
            olderr = [
                max(
                    pop[j] - float(rows[j]["envelope_lower"]),
                    float(rows[j]["envelope_upper"]) - pop[j],
                )
                for j in ix
            ]
            band = sum(abs(k) * e for k, e in zip(w, olderr))
            lo, hi = float(r["envelope_lower"]), float(r["envelope_upper"])
            out.append(
                dict(
                    run=run,
                    index=i,
                    phase=t,
                    role=(
                        "calibration"
                        if i in ix
                        else (
                            "reserved arc"
                            if abs(delta[i]) < pi / 3
                            else "other reserved"
                        )
                    ),
                    observed=pop[i],
                    envelope_lower=lo,
                    envelope_upper=hi,
                    prediction=pred,
                    standard=ref,
                    prediction_minus_observed=pred - pop[i],
                    standard_minus_observed=ref - pop[i],
                    prediction_minus_standard=pred - ref,
                    prediction_envelope=band,
                    envelopes_overlap=pred + band >= lo and pred - band <= hi,
                    phase_blind=mean(y),
                )
            )
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    arg = parser.parse_args()
    rows = forecasts()
    with arg.out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
