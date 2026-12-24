"""Reproduce the spin-orientation, mixture and held-out projection comparisons."""

import csv
from fractions import Fraction as F
from math import sqrt
from statistics import mean

from .model import (DISPLAY, H, HERE, LABELS, Z, h_from_y, ideal, measured,
                    physical_populations, route_weights, z_from_y)


def rms(values):
    return sqrt(mean(v*v for v in values))


def row(data, preparation):
    return {p: data[preparation, p] for p in LABELS}


def orientation(data):
    for prep in ("Z2", "Z3"):
        r = row(data, prep)
        observed = r["Z3"] - r["Z2"]
        forecast = z_from_y(r, "Z3") - z_from_y(r, "Z2")
        # From the Born rule: the difference of the two plane projectors
        # (sum of + and - in each plane) equals the Zeeman spin observable.
        standard = r["Y2+"] + r["Y2-"] - r["Y3+"] - r["Y3-"]
        yield prep, observed, forecast, standard


def mixtures(data):
    for name, weights in route_weights():
        contrast = {p: sum(w * data[s, p] for s, w in weights.items()) for p in LABELS}
        for p in LABELS:
            nominal = sum(w * ideal(s, p) for s, w in weights.items())
            yield name, p, contrast[p], nominal


def held_out(data):
    for prep in LABELS:
        r = row(data, prep)
        for target in H:
            yield prep, target, r[target], h_from_y(r, target), ideal(prep, target)


def range_for_contrast(terms):
    """Propagate the stated per-cell decoding allowance before differencing."""
    lo = hi = 0
    for weight, value in terms:
        a, b = max(0, value-DISPLAY), min(1, value+DISPLAY)
        lo += min(weight*a, weight*b)
        hi += max(weight*a, weight*b)
    return lo, hi


def describe():
    data = measured()
    for prep, y, h, s in orientation(data):
        _, minus, plus = physical_populations(row(data, prep))
        print(f"{prep} orientation: observed {float(y):+.4f}, predicted {float(h):+.4f}, "
              f"physical population fit {float(plus-minus):+.4f}")
    hh = list(held_out(data))
    reconstructed = rms(pred-y for _, _, y, pred, nominal in hh)
    nominal = rms(target-y for _, _, y, pred, target in hh)
    diagonal = rms(F(1, 3)-y for _, _, y, pred, target in hh)
    print(f"52 reserved H probes: reconstructed RMS {reconstructed:.5f}, "
          f"nominal {nominal:.5f}, diagonal-only {diagonal:.5f}")
    all_routes = list(mixtures(data))
    for name, weights in route_weights():
        block = {p: value for n, p, value, _ in all_routes if n == name}
        outside = 0
        for p in LABELS:
            lo, hi = range_for_contrast((w, data[s, p]) for s, w in weights.items())
            outside += not lo <= 0 <= hi
        worst = max(block, key=lambda p: abs(block[p]))
        # For a difference of two unit-trace states the constant 1/3 cancels.
        residual = [h_from_y(block, h) - F(1, 3) - block[h] for h in H]
        print(f"{name}: RMS {rms(block.values()):.4f}, max {float(block[worst]):+.4f} "
              f"at {worst}, outside decoding allowance {outside}/13, "
              f"H RMS equality {rms(block[h] for h in H):.4f}, measured mismatch {rms(residual):.4f}")
    for family, total in ((Z, F(1)), (H, F(4, 3))):
        violations = []
        for prep in LABELS:
            lo, hi = range_for_contrast((1, data[prep, p]) for p in family)
            if not lo <= total <= hi:
                violations.append(prep)
        print(f"{family[0][0]} sum outside decoding allowance: {len(violations)}/13 {violations}")
    with (HERE/"projections.csv").open(newline="") as stream:
        r = list(csv.DictReader(stream))
    print("Maximum ideal-panel decoding error", float(max(abs(F(x["figure4b"])-ideal(
        x["preparation"], x["probe"])) for x in r)))
    print("Maximum repeat-display difference", float(max(abs(F(x["figure4c_bar"])-
        F(x["probability"])) for x in r if x["figure4c_bar"])))


if __name__ == "__main__":
    describe()
