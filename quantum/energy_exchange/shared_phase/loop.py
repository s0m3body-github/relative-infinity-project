"""Propagate the terminal contrast backward on the finite, open register path.
All polynomial coefficients and error bounds use exact integers and fractions.
"""

from fractions import Fraction as Q
from math import comb, factorial
import numpy as np

from gravity.quantum_exchange.triangle.registers import packet
from simulator.local import pi_interval

ORDER = 48


def next_bands(bands, order, size):
    """Upper diagonals of [A,C] on a path, given C^T=(-1)^order C."""
    result = {}
    for d in range((order + 1) % 2, min(size - 1, order + 1) + 1, 2):
        v = np.zeros(size - d, dtype=object)
        upper = bands.get(d + 1)
        if upper is not None:
            v[1:] += upper
            v[:-1] -= upper
        if d:
            lower = bands[d - 1]
            v += lower[1:] - lower[:-1]
        else:
            v *= 1 - (-1) ** order
        result[d] = v
    return result


def polynomials(width=128, order=ORDER):
    """For lag j, multiply by cos(j phi) for even j or sin(j phi) for odd j."""
    amps, _ = packet(width, 0)
    size = len(amps)
    norm = sum(v * v for v in amps)
    w = np.asarray(amps[1::3], dtype=object)
    bands = {0: np.array([(-1, 0, 1)[i % 3] for i in range(size)], dtype=object)}
    polys = [[Q(0)] * (order + 1) for _ in range(min(order // 3, 2 * width) + 1)]
    for k in range(order + 1):
        for lag, poly in enumerate(polys):
            diag = bands.get(3 * lag)
            if diag is None:
                continue
            a = w[: len(w) - lag] * w[lag:]
            total = int(a @ diag[1::3])
            sign = (1, -1, -1, 1)[k % 4]
            poly[k] = Q(sign * (2 if lag else 1) * total, norm * factorial(k))
        if k < order:
            bands = next_bands(bands, k, size)
    return polys


def terms_at(polys, x, phase):
    terms = []
    for j, poly in enumerate(polys):
        value = Q(0)
        for c in reversed(poly):
            value = value * x + c
        q = j * phase % 4
        phase_factor = (1, 0, -1, 0)[q] if j % 2 == 0 else (0, 1, 0, -1)[q]
        terms.append(value * phase_factor)
    return terms


def argument(time_ns):
    lo, hi = pi_interval(50)
    cycles = Q(2 * time_ns, 1000)
    x = Q(round(cycles * (lo + hi) * 10**12), 10**12)
    dx = max(abs(x - 2 * cycles * p) for p in (lo, hi))
    return x, dx


def remainder(x, order):
    return (4 * abs(x)) ** (order + 1) / factorial(order + 1)


def bernstein(polys, xmax):
    """Exact Bernstein coefficients on [0,xmax] for all lag polynomials."""
    degree = len(polys[0]) - 1
    factors = [xmax**k / comb(degree, k) for k in range(degree + 1)]
    base = [[p[k] * factors[k] for k in range(degree + 1)] for p in polys]
    return [
        [sum(row[k] * comb(j, k) for k in range(j + 1) if row[k]) for row in base]
        for j in range(degree + 1)
    ]


def uniform_error(bern, weights, tail_norm, xmax):
    # All phases are allowed. The same Bernstein basis represents every harmonic.
    return max(
        sum((1 - w) * abs(b) for w, b in zip(weights, row, strict=True)) for row in bern
    ) + tail_norm * remainder(xmax, len(bern) - 1)


def optimality_certificate(polys, cutoff, tolerance):
    """Exclude every shift-invariant random phase kernel of bandwidth <= cutoff.
    Use the antisymmetric pair of full-model predictions at 200 ns. Exact symmetric Toeplitz
    prediction-error recursion checks positivity of every leading principal minor.
    """
    x, dx = argument(200)
    odd = [v if j % 2 else Q(0) for j, v in enumerate(terms_at(polys, x, 1))]
    # Corrections to both the convolved and unmodified contrast have norm <= this.
    error = remainder(x, len(polys[0]) - 1) + 4 * dx
    threshold = sum(odd) + tolerance + 2 * error
    scale = 10**9
    # Rounding each positive-distance coefficient costs <= 1/(2 scale) per entry.
    off = [round(scale * v / 2) for v in odd[1:]]
    diag = (-threshold * scale) // 1 - len(off)
    column = [diag, *off] + [0] * max(0, cutoff - len(off))
    # Schur complement of the Toeplitz matrix, extending one row/column at a time.
    prediction = []
    pivot = Q(diag)
    if pivot <= 0:
        return False
    for k in range(1, cutoff + 1):
        reflection = (
            column[k]
            - sum(a * b for a, b in zip(prediction, column[k - 1 : 0 : -1]) if b)
        ) / pivot
        prediction = [
            a - reflection * b for a, b in zip(prediction, reversed(prediction))
        ] + [reflection]
        pivot *= 1 - reflection**2
        if pivot <= 0:
            return False
    return True


def sine_taper(cutoff, lag_count):
    from simulator.local import rotation

    v = [
        round(10**8 * rotation(Q(j + 1, 2 * (cutoff + 2)), bits=32)[1])
        for j in range(cutoff + 1)
    ]
    norm = sum(a * a for a in v)
    return [Q(sum(a * b for a, b in zip(v, v[j:])), norm) for j in range(lag_count)]


def all_phase_bound(bern, weights, xmax, grid=256, bits=32):
    """Bernstein enclosure in time and a second-derivative enclosure between phase samples."""
    from simulator.local import rotation

    order = len(bern) - 1
    # Every harmonic is a polynomial in sin(phi), so [-pi/2,pi/2] suffices.
    coords = [
        [rotation(Q(j * k, grid), bits)[j % 2] for j in range(len(weights))]
        for k in range(-grid // 4, grid // 4 + 1)
    ]
    spacing = 2 * pi_interval(50)[1] / grid
    upper = Q(0)
    for row in bern:
        a = [(1 - w) * b for w, b in zip(weights, row, strict=True)]
        sampled = max(
            abs(sum(c * v for c, v in zip(a, point) if c)) for point in coords
        )
        interpolation = spacing**2 * sum(j * j * abs(c) for j, c in enumerate(a)) / 8
        upper = max(upper, sampled + interpolation + sum(map(abs, a)) / 2**bits)
    return upper + 2 * remainder(xmax, order)
