"""Enclose the complete upper population and close the resolved-line intensity sum."""

from fractions import Fraction as Q
from math import hypot, sqrt

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational
from simulator.local import rotation

from . import selection


def population_interval(turns, helicity_squared, photons=1, tolerance="1e-9"):
    """Initially uniform lower manifold. Turns measure signed amplitude angle / 2π.

    For a prescribed field use photons=1 and its actual pulse area.
    For a number state use the single-photon area and its occupation.
    """
    turns, u2, tol = map(rational, (turns, helicity_squared, tolerance))
    if not 0 <= u2 <= 1 or type(photons) is not int or photons < 0 or tol <= 0:
        raise ValueError(
            "Require 0 ≤ helicity² ≤ 1, a nonnegative occupation and positive tolerance."
        )
    if not photons or not turns:
        return Q(0), Q(0)
    bits = 16
    while True:
        scale = 1 << bits
        low, high = root_bounds(1 + 24 * u2, scale)
        eigenvalues = (
            ((7 - high) / 12, (7 - low) / 12),
            (Q(1, 2), Q(1, 2)),
            ((7 + low) / 12, (7 + high) / 12),
        )
        lower, upper = Q(0), Q(0)
        for left, right in eigenvalues:
            lo = root_bounds(photons * left, scale)[0]
            hi = root_bounds(photons * right, scale)[1]
            _, sine = rotation(turns * (lo + hi) / 2, bits)
            radius = Q(22, 7) * abs(turns) * (hi - lo) + Q(1, scale)
            lower += max(Q(0), sine**2 - radius)
            upper += min(Q(1), sine**2 + radius)
        if upper - lower <= 3 * tol:
            return lower / 3, upper / 3
        bits *= 2


def rate_closure(rows, model="counting"):
    """Predict the last x rate using five other rates. Errors are fit-only."""

    def strength(axis, q):
        if model == "counting":
            return float(selection.weight(1, 1, q))
        if model not in ("hyperfine", "finite bias"):
            raise ValueError("Unknown line strength model.")
        bias = hypot(*selection.bias(axis)) if model == "finite bias" else 0
        return (selection.spin_moment(q, bias) / selection.spin_moment(1, 0)) ** 2

    def terms(row):
        axis, q = row["axis"], int(row["q"])
        rate = float(row["effective_khz"])
        weight = strength(axis, q)
        return rate**2 / weight, 2 * rate * float(row["fit_se_khz"]) / weight

    levels = {(r["axis"], int(r["q"])): r for r in rows}
    sz = sum(terms(levels["z", q])[0] for q in (-1, 0, 1))
    used = [levels["z", q] for q in (-1, 0, 1)] + [levels["x", q] for q in (0, 1)]
    remainder = sz - sum(terms(r)[0] for r in used[3:])
    if remainder <= 0:
        raise ValueError("Calibration data admit no positive final rate.")
    target_weight = strength("x", -1)
    predicted = sqrt(target_weight * remainder)
    sigma = target_weight * hypot(*(terms(r)[1] for r in used)) / (2 * predicted)
    return predicted, sigma


if __name__ == "__main__":
    for u2 in (0, 1):
        lo, hi = population_interval("1/4", u2)
        print("helicity squared, population interval:", u2, float(lo), float(hi))
    for model in ("counting", "hyperfine", "finite bias"):
        print(model, rate_closure(selection.readings(), model))
