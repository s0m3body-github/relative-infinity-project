"""Finite lower bounds for the RMS error of any common linear spin readout."""

from fractions import Fraction as F
from math import isqrt

from .model import LABELS, measured


def gram(data):
    return [[sum(data[s, p]*data[s, q] for s in LABELS) for q in LABELS] for p in LABELS]


def above(matrix, threshold):
    """Count singular values exceeding threshold using exact symmetric elimination."""
    a = [[v - (threshold**2 if i == j else 0) for j, v in enumerate(row)]
         for i, row in enumerate(matrix)]
    positive = 0
    for i in range(len(a)):
        pivot = a[i][i]
        if pivot == 0:
            raise ValueError("This threshold needs a different elimination pivot")
        positive += pivot > 0
        for j in range(i+1, len(a)):
            factor = a[j][i] / pivot
            for k in range(i+1, len(a)):
                a[j][k] -= factor * a[i][k]
    return positive


def lower_rms(matrix, thresholds):
    """A squared Frobenius-tail lower bound from decreasing singular-value floors."""
    for order, value in thresholds:
        if above(matrix, value) < order:
            raise ValueError(f"Unverified floor for singular value {order}")
    return sum(value**2 for _, value in thresholds) / len(matrix)**2


def certificates(data):
    # Candidate floors are thousandth-rounded down. Inertia checks every one.
    tail = [(i, F(v, 1000)) for i, v in enumerate([304, 226, 145, 139, 83, 15, 5], 7)]
    a = gram(data)
    return {rank: lower_rms(a, [(k,v) for k,v in tail if k > rank]) for rank in (6, 9)}


if __name__ == "__main__":
    for rank, lower2 in certificates(measured()).items():
        floor = isqrt(10**12 * lower2.numerator // lower2.denominator)
        print(f"Rank <= {rank}: RMS >= {floor/10**6:.6f}; exact squared floor {lower2}")
