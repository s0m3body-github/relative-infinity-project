"""Outer critical impact parameter of the conditional static, spherical ray model."""

from fractions import Fraction as F

from gravity.spherical_collapse.exterior.interval import I

from .contacts import area_radius, edge_histogram


def critical_curve(cycle):
    return _curve(edge_histogram(cycle))


def _curve(weights):
    fixed, single, double = weights
    if fixed == 1:
        raise ValueError("There is no circular light orbit for this ring.")
    low, high = F(0), F(1)
    for _ in range(80):
        f = (low + high) / 2
        numerator = (
            2 * fixed * f**4
            + 3 * single * f**3
            + 4 * double * f * f
            - single * f
            - 2 * double
        )
        if numerator == 0:
            low = high = f
            break
        if numerator < 0:
            low = f
        else:
            high = f
    rate = I(low, high)
    label = 1 / (1 - rate * rate)
    area = area_radius(label, rate, weights)
    impact = area / rate
    return label, area, impact, 2 * impact / (3 * I(3).sqrt()) - 1


def max_same_pair_weight(upper_delta):
    """Translate a positive observational upper edge into a threshold for balanced rings."""
    low, high = F(0), F(1, 2)
    if not 0 < upper_delta < _curve((high, 0, high))[-1].low:
        raise ValueError("This inversion needs a threshold inside the family.")
    for _ in range(48):
        mid = (low + high) / 2
        delta = _curve((mid, 1 - 2 * mid, mid))[-1]
        if delta.high < upper_delta:
            low = mid
        elif delta.low > upper_delta:
            high = mid
        else:
            break
    return I(low, high)
