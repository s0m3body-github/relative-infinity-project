"""Test fixed full- and half-speed predictions on all three qubit preparations."""

import argparse
from fractions import Fraction as Q
from math import cos, hypot, pi, sin, sqrt
from pathlib import Path
from statistics import mean

from foundations.local_dynamics.phase_carrier.study import table, save
from simulator.energy_path import propagate

HERE = Path(__file__).resolve().parent


def overlap(omega, ns, speed):
    # H/h in units of 2.5 MHz. Positive and negative drives share site shifts.
    bond = omega / Q(5, 2)
    assert bond.denominator == 1
    state = propagate(
        ([1, 1], [0, 0]),
        speed * Q(1, 400),
        ns,
        diagonal=[0, 5],
        bonds=[int(bond)],
        bits=44,
    )
    re = Q(sum(state.real), 2 * state.denominator)
    im = Q(sum(state.imag), 2 * state.denominator)
    return hypot(float(re), float(im))


def reference(omega, ns, speed):
    gap = hypot(12.5, 2 * float(omega))
    angle = pi * gap * float(ns * speed) / 1000
    return hypot(cos(angle), 2 * float(omega) * sin(angle) / gap)


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    data = table(HERE / "data/qubit_overlaps.csv")
    points = []
    for r in data:
        omega, ns = Q(r["drive_MHz"]), Q(r["ns"])
        obs = float(r["overlap"])
        for speed in (Q(1), Q(1, 2)):
            predicted = overlap(omega, ns, speed)
            standard = reference(omega, ns, speed)
            assert abs(predicted - standard) < 1e-12
            points.append(
                dict(
                    **r,
                    speed=str(speed),
                    predicted=predicted,
                    analytic_same_scale=standard,
                    minus_observed=predicted - obs,
                    analytic_minus_observed=standard - obs,
                    finite_minus_analytic=predicted - standard,
                )
            )
    save(out / "qubit_predictions.csv", points)
    scores = []
    for omega in ("-2.5", "0", "2.5"):
        for speed in ("1", "1/2"):
            selected = [
                p for p in points if p["drive_MHz"] == omega and p["speed"] == speed
            ]
            gap = hypot(12.5, 2 * float(omega))
            first_min = 500 / (float(Q(speed)) * gap)
            near = min(selected, key=lambda p: abs(float(p["ns"]) - first_min))
            inside = first_min <= max(float(p["ns"]) for p in selected)
            scores.append(
                dict(
                    drive_MHz=omega,
                    speed=speed,
                    points=len(selected),
                    first_min_ns=first_min,
                    min_in_record=inside,
                    ideal_min=abs(2 * float(omega)) / gap,
                    nearest_ns=near["ns"],
                    nearest_observed=near["overlap"],
                    spread=near["spread"],
                    nearest_predicted=near["predicted"],
                    rms=sqrt(mean(p["minus_observed"] ** 2 for p in selected)),
                )
            )
    save(out / "qubit_scores.csv", scores)
    by_time = {(r["drive_MHz"], r["ns"]): float(r["overlap"]) for r in data}
    diffs = [
        by_time["2.5", r["ns"]] - float(r["overlap"])
        for r in data
        if r["drive_MHz"] == "-2.5"
    ]
    print(
        f"Opposite-drive differences: RMS {sqrt(mean(d*d for d in diffs)):.6f}, max {max(map(abs,diffs)):.6f}"
    )
    for r in scores:
        print(
            r["drive_MHz"],
            r["speed"],
            r["rms"],
            r["nearest_ns"],
            r["nearest_observed"],
            r["spread"],
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/budget-composition"))
    run(parser.parse_args().out)
