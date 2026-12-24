"""Independently test the singlet S-wave part of a static collision law on H-minus."""

from fractions import Fraction as F
from functools import cache
from math import comb, factorial, sqrt
import sys
import numpy as np
from scipy.linalg import eigh
from .hydride_occupation import (
    GAP_LOW,
    GAP_HIGH,
    WAVENUMBERS_PER_HARTREE,
    experimental_limit,
    overlap_floor,
)
from .matrix_search import couplings
from .parallel_reductions import parents
from .science import evidence, verdict

BASIS = [
    ("1", "1", "0"),
    ("1.075", ".48", "0"),
    ("1.075", ".48", "-.10"),
    ("1.1", ".55", ".18"),
    (".95", ".30", ".04"),
    ("1.4", ".34", ".1"),
    ("1.7", ".65", ".25"),
    (".8", ".8", ".1"),
    (".85", ".25", "0"),
    (".8", ".42", "-.08"),
    ("1.25", "1.05", ".03"),
    ("1.6", ".25", "-.04"),
    ("2", ".8", "-.25"),
    (".95", ".2", "-.06"),
    ("1.5", ".45", ".7"),
    ("1.0", ".75", "-.35"),
]
POLY = {2: (F(1), -F(1, 2)), 3: (F(1), -F(2, 3), F(2, 27))}


@cache
def monomials(i, j, k):
    terms = {}
    for l in range(i + 1):
        for m in range(j + 1):
            for n in range(k + 1):
                key = (l + m, i - l + n, j - m + k - n)
                terms[key] = terms.get(key, 0) + comb(i, l) * comb(j, m) * comb(k, n)
    return tuple(
        (a, b, c, v * factorial(a) * factorial(b) * factorial(c))
        for (a, b, c), v in terms.items()
    )


@cache
def integral(rates, i, j, k):
    a, b, c = rates
    return sum(
        v / (a ** (p + 1) * b ** (q + 1) * c ** (s + 1))
        for p, q, s, v in monomials(i, j, k)
    )


def rates(left, right):
    a, b, c = [x + y for x, y in zip(left, right, strict=True)]
    return a + b, a + c, b + c


def element(left, right):
    a, b, c = left
    A, B, C = right
    rr = rates(left, right)

    def I(i, j, k):
        return integral(rr, i, j, k)

    n = I(1, 1, 1)
    kinetic = (
        (a * A + b * B + 2 * c * C) * n
        + (a * C + c * A) * (I(2, 1, 0) - I(0, 3, 0) + I(0, 1, 2)) / 2
        + (b * C + c * B) * (I(1, 2, 0) - I(3, 0, 0) + I(1, 0, 2)) / 2
    ) / 2
    return n, kinetic - I(0, 1, 1) - I(1, 0, 1) + I(1, 1, 0)


def symmetric(v):
    a, b, c = v
    return ((a, b, c), (b, a, c))


def orbit(n):
    v = (F(1), F(1, n), F(0))
    return [(v, 0, i, a) for i, a in enumerate(POLY[n])] + [
        (symmetric(v)[1], i, 0, a) for i, a in enumerate(POLY[n])
    ]


def pair_product(n, m):
    return sum(
        u * v * integral(rates(a, b), i + k + 1, j + l + 1, 1)
        for a, i, j, u in orbit(n)
        for b, k, l, v in orbit(m)
    )


@cache
def calibration(size):
    basis = [tuple(map(F, v)) for v in BASIS[:size]]
    n = [[F(0)] * size for _ in basis]
    h = [[F(0)] * size for _ in basis]
    for i, a in enumerate(basis):
        for j in range(i + 1):
            v = [element(x, y) for x in symmetric(a) for y in symmetric(basis[j])]
            n[i][j] = n[j][i] = sum(b for b, _ in v)
            h[i][j] = h[j][i] = sum(b for _, b in v)
    _, vec = eigh(np.array(h, float), np.array(n, float), subset_by_index=[0, 0])
    w = [F(round(x * 10**8), 10**8) for x in vec[:, 0]]

    def quadratic(mat):
        return sum(u * v * mat[i][j] for i, u in enumerate(w) for j, v in enumerate(w))

    norm = quadratic(n)
    energy = quadratic(h) / norm
    overlaps = []
    for level in (2, 3):
        value = sum(
            w[i] * t * integral(rates(x, y), k + 1, l + 1, 1)
            for i, a in enumerate(basis)
            for x in symmetric(a)
            for y, k, l, t in orbit(level)
        )
        overlaps.append(float(value) / sqrt(float(norm * pair_product(level, level))))
    if not -0.5 - GAP_HIGH < float(energy) < -0.5:
        raise ArithmeticError("Invalid variational energy")
    return dict(
        size=size,
        energy=float(energy),
        rational_energy=[str(energy.numerator), str(energy.denominator)],
        trial_weights=[str(z) for z in w],
        overlaps=overlaps,
        fidelity_lower=(-0.5 - float(energy) - 1e-12) / GAP_HIGH,
    )


def bound(k, cal, extra):
    lim = experimental_limit(extra)
    delta = lim["allowed_shift_cm"] / WAVENUMBERS_PER_HARTREE
    neg = (
        6082.99 + 2 * 0.15 - (6083.06447 - 2 * 0.00068) + extra
    ) / WAVENUMBERS_PER_HARTREE
    vals, axes = eigh(k)
    a = np.asarray(cal["overlaps"])
    # Use the signed trial amplitude and the normalized angle triangle inequality.
    tol = 1e-10 * (1 + max(abs(vals)))
    rayleigh = cal["energy"] + a @ k @ a + tol
    attractive = rayleigh < -0.5 - GAP_HIGH - neg
    lower = None
    if vals[0] >= 0:
        bare = [
            overlap_floor(max(0.0, abs(v) - 1e-11), sqrt(cal["fidelity_lower"]))
            for v in axes.T @ a
        ]
        loaded = [overlap_floor(v, sqrt(max(0.0, 1 - delta / GAP_LOW))) for v in bare]
        lower = float(vals @ np.square(loaded)) - tol
    repulsive = lower is not None and lower > delta
    return dict(
        excluded=bool(attractive or repulsive),
        attractive_trial=bool(attractive),
        positive_shift=bool(repulsive),
        rayleigh_upper=rayleigh,
        conditional_penalty_lower=lower,
        allowed_up_hartree=delta,
        allowed_down_hartree=neg,
    )


if __name__ == "__main__":
    source, size = sys.argv[1:]
    size = int(size)
    pk, hashes = parents(("hydrogen-matrix-freeze", "hydrogen-matrix-robust-freeze"))
    ((p, f),) = pk
    d = next(iter(f.values()))
    expected = ("34", 100.0) if source == "calibration" else (source, 54.4)
    if (d["model"], d["energy"]) != expected:
        raise ValueError("Different collision fit")
    cal = calibration(size)
    scores = {}
    for family, r in d["best"].items():
        k = couplings(family, np.array([r["strengths"]]), 0)[0, 0]
        scores[family] = {
            str(extra): bound(k, cal, extra) for extra in (0.0, 1.0, 10.0)
        }
    evidence(
        "pair-affinity", dict(inputs=hashes, source=source, cal=cal, scores=scores)
    )
    verdict("diagnostic")
