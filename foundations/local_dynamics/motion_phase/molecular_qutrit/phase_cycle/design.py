"""Finite phase-cycle extrapolation. Nodes are cosines of symmetric phase pairs."""

from fractions import Fraction as F


def rule(degree, edge=F(1, 2)):
    """Weights on pair means, in increasing order of cosine. Count pi once."""
    if degree not in (1, 2) or not -1 < edge < 1:
        raise ValueError("Require one or two harmonics and an interior cosine cutoff")
    edge = F(edge)
    nodes = (F(-1), edge) if degree == 1 else (F(-1), (edge - 1) / 2, edge)
    weights = []
    for x in nodes:
        w = F(1)
        for y in nodes:
            if x != y:
                w *= (1 - y) / (x - y)
        weights.append(w)
    return nodes, tuple(weights)


def sharp_gain(degree, edge=F(1, 2)):
    """Chebyshev lower bound on worst-case bounded-error amplification."""
    rule(degree, edge)
    t = (3 - F(edge)) / (1 + F(edge))
    return t if degree == 1 else 2 * t * t - 1


def interval(means, allowances, weights):
    """Simultaneous absolute allowances on the observed phase-pair means."""
    centre = radius = F(0)
    for y, e, w in zip(means, allowances, weights, strict=True):
        if e < 0:
            raise ValueError("Negative allowance")
        centre += w * y
        radius += abs(w) * e
    return centre - radius, centre + radius
