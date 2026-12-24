"""Finite projectors and linear probe identities in the authors' Zeeman basis."""

import csv
from fractions import Fraction as F
from pathlib import Path

DISPLAY = F(4, 510)

Z = ("Z1", "Z2", "Z3")
PLUS = ("Y1+", "Y2+", "Y3+")
MINUS = ("Y1-", "Y2-", "Y3-")
H = ("H0", "H1", "H2", "H3")
LABELS = Z + PLUS + MINUS + H
RAYS = dict(zip(LABELS, (
    (1, 0, 0), (0, 1, 0), (0, 0, 1),
    (0, 1, 1), (1, 0, 1), (1, 1, 0),
    (0, 1, -1), (-1, 0, 1), (1, -1, 0),
    (1, 1, 1), (-1, 1, 1), (1, -1, 1), (1, 1, -1),
), strict=True))
PAIRS = ((1, 2), (0, 2), (0, 1))
HERE = Path(__file__).resolve().parent


def ideal(preparation, probe):
    v, w = RAYS[preparation], RAYS[probe]
    return F(sum(a*b for a, b in zip(v, w))**2, sum(a*a for a in v)*sum(b*b for b in w))


def measured(path=HERE / "projections.csv"):
    with path.open(newline="") as stream:
        return {(r["preparation"], r["probe"]): F(r["probability"])
                for r in csv.DictReader(stream)}


def linear(weights, values):
    return sum(weight * values[label] for label, weight in weights.items())


def h_weights(target):
    """Trace one supplies 1/3. These weights recover the real coherences."""
    v = RAYS[target]
    weights = {}
    for i, (j, k) in enumerate(PAIRS):
        weights[PLUS[i]] = F(v[j]*v[k], 3)
        weights[MINUS[i]] = -weights[PLUS[i]]
    return weights


def z_from_y(row, axis):
    i = Z.index(axis)
    return 1 - row[PLUS[i]] - row[MINUS[i]]


def physical_populations(row):
    """Least squares on the three measured plane sums at nonnegative unit trace."""
    values = [z_from_y(row, axis) for axis in Z]
    ordered = sorted(values, reverse=True)
    for k in range(1, len(ordered) + 1):
        offset = (sum(ordered[:k]) - 1)/k
        if k == len(ordered) or ordered[k] <= offset:
            return [max(F(0), v-offset) for v in values]
    raise ArithmeticError("Empty population simplex")


def h_from_y(row, target):
    return F(1, 3) + linear(h_weights(target), row)


def route_weights():
    """Each difference compares two disjoint ensembles of preparation records."""
    for i, (j, k) in enumerate(PAIRS):
        yield PLUS[i][:2], {PLUS[i]: F(1, 2), MINUS[i]: F(1, 2),
                             Z[j]: -F(1, 2), Z[k]: -F(1, 2)}
    yield "tetrahedron", {**dict.fromkeys(H, F(1, 4)), **dict.fromkeys(Z, -F(1, 3))}
