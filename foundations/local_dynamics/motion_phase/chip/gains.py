"""Exact feasibility witnesses for four position-independent squared-amplitude gains."""

from fractions import Fraction as Q
from .closure import COEFF, FIELDS, complete, grid, readings


def lower_constraint(row, sign, error):
    """The smallest signed imbalance allowed by each amplitude interval.

    The result dotted with nonnegative squared gains must be ≤ 0 for either sign.
    """
    values = []
    for k in FIELDS:
        coeff = sign * COEFF[k]
        edge = row[k] * (1 - error) if coeff > 0 else (row[k] + 1) * (1 + error)
        values.append(coeff * edge**2)
    return values


def certificate():
    rows = {(r["row"], r["col"]): r for r in grid(readings()) if complete(r)}
    below, above = Q(1479, 10000), Q(148, 1000)
    # Candidate multipliers located by linear programming. Their exact integer
    # values and the digitized bins suffice to verify the separation.
    witness = (
        (72, 54, 1, 39830),
        (72, 62, -1, 5963),
        (76, 50, 1, 364712),
        (80, 54, -1, 589494),
    )
    combined = [Q(0)] * 4
    for row, col, sign, mult in witness:
        constraint = lower_constraint(rows[row, col], sign, below)
        combined = [v + mult * b for v, b in zip(combined, constraint, strict=True)]
    assert (
        min(combined) > 0
    )  # Contradicts dot(combined,gains) ≤ 0 for any nonzero gains ≥ 0.
    gains = (339377, 138966, 418379, 103278)
    maximum = max(
        sum(v * g for v, g in zip(lower_constraint(r, s, above), gains, strict=True))
        for r in rows.values()
        for s in (-1, 1)
    )
    assert maximum < 0 and len(rows) == 32
    return below, above, combined, maximum


def restricted_gain_threshold(shared_relative_gain):
    """Bracket the minimum local amplitude allowance with fixed or two-group gains."""
    rows = [r for r in grid(readings()) if complete(r)]

    def feasible(error):
        lower, upper = Q(0), None
        for r in rows:
            plus = lower_constraint(r, 1, error)
            minus = lower_constraint(r, -1, error)
            # With one squared gain g on both circular maps, the two signed
            # inequalities give a pixel-specific allowed interval for g.
            lo = -sum(minus[2:]) / sum(minus[:2])
            hi = -sum(plus[2:]) / sum(plus[:2])
            lower = max(lower, lo)
            upper = hi if upper is None else min(upper, hi)
        return lower <= upper if shared_relative_gain else lower <= 1 <= upper

    lo, hi = Q(0), Q(1, 2)
    assert not feasible(lo) and feasible(hi)
    while hi - lo > Q(1, 1000000):
        mid = (lo + hi) / 2
        if feasible(mid):
            hi = mid
        else:
            lo = mid
    return lo, hi


def weak_pulse_imbalance_bound(max_half_angle):
    """Shared positive spatial weighting, normalized readout, resonant two-state pulses."""
    if isinstance(max_half_angle, float):
        raise TypeError("Supply a rational upper bound on the half angle in radians.")
    u = Q(max_half_angle)
    if not 0 < u <= 1:
        raise ValueError("Use a positive upper bound of at most one radian.")
    epsilon = u * u / 3
    return epsilon / (2 - epsilon)


if __name__ == "__main__":
    for name, relative in (("nominal", False), ("one relative circular gain", True)):
        print(
            name,
            "local allowance",
            *[float(x) for x in restricted_gain_threshold(relative)]
        )
    lo, hi, coeffs, maximum = certificate()
    print(
        "Necessary local amplitude allowance exceeds",
        float(lo),
        "and",
        float(hi),
        "suffices.",
    )
    print("Lower witness coefficients:", *[str(x) for x in coeffs])
    print("Upper witness maximum constraint:", maximum)
    print(
        "Normalized imbalance for half angle ≤ 1/4:",
        weak_pulse_imbalance_bound(Q(1, 4)),
    )
