"""Rigorous Bernstein enclosures for the two temporal endpoint minors on the full spatial torus."""

from functools import lru_cache
from itertools import product
from math import comb, lcm, prod
from fractions import Fraction as F
import numpy as np
from flint import fmpq as Q, fmpq_mat
from .dispersion import physical_at
from .symbol import MASKS, symbol

SIGNS = tuple(product((1, -1), repeat=3))


def half_angle_coeff(t, k):
    return sum(
        (-1) ** j * comb(3 - k, j) * comb(3 + k, t - j)
        for j in range(max(0, t - 3 - k), min(t, 3 - k) + 1)
    )


@lru_cache(maxsize=1)
def transform():
    return np.array(
        [[half_angle_coeff(t, k) for k in range(-3, 4)] for t in range(7)], dtype=object
    )


def multiply_axis(table, array, axis):
    moved = np.moveaxis(array, axis, 0)
    out = (table @ moved.reshape(moved.shape[0], -1)).reshape(
        (len(table), *moved.shape[1:])
    )
    return np.moveaxis(out, 0, axis)


@lru_cache(maxsize=None)
def power_form(tilt, w, chart):
    d = physical_at(tilt, w)
    denominator = lcm(*(int(v.q) for v in d.values()))
    coeff = np.zeros((7, 7, 7), dtype=object)
    for k, v in d.items():
        assert all(abs(n) <= 3 for n in k)
        coeff[tuple(n + 3 for n in k)] = int(v * denominator) * prod(
            s if n % 2 else 1 for s, n in zip(chart, k)
        )
    for axis in range(3):
        coeff = multiply_axis(transform(), coeff, axis)
    for k in np.ndindex(coeff.shape):
        p = sum(k)
        if p % 2:
            assert coeff[k] == 0
        if p % 4 == 2:
            coeff[k] = -coeff[k]
    return coeff, denominator


@lru_cache(maxsize=None)
def bernstein_table(n):
    den = lcm(*(comb(n, j) for j in range(n + 1)))
    matrix = np.array(
        [
            [comb(i, j) * (den // comb(n, j)) if j <= i else 0 for j in range(n + 1)]
            for i in range(n + 1)
        ],
        dtype=object,
    )
    return matrix, den


def bernstein(coeff, den):
    for axis, n in enumerate(coeff.shape):
        mat, scale = bernstein_table(n - 1)
        coeff = multiply_axis(mat, coeff, axis)
        den *= scale
    return coeff, den


def split(coeff, axis):
    v = np.moveaxis(coeff, axis, 0)
    n = len(v) - 1
    left, right = np.empty_like(v), np.empty_like(v)
    for i in range(n + 1):
        left[i] = v[0] * (2 ** (n - i))
        right[n - i] = v[-1] * (2 ** (n - i))
        v = v[:-1] + v[1:]
    return np.moveaxis(left, 0, axis), np.moveaxis(right, 0, axis), 2**n


def hull(coeff, den):
    bound = None
    count = 0
    stack = [(coeff, den, 0)]
    while stack:
        b, d, depth = stack.pop()
        low = b.min()
        if low > 0:
            val = F(low, d)
            bound = val if bound is None else min(bound, val)
            count += 1
        else:
            if depth >= 60:
                raise ArithmeticError(
                    f"Unresolved Bernstein box after {depth} coordinate bisections"
                )
            left, right, scale = split(b, depth % 3)
            stack.extend([(left, d * scale, depth + 1), (right, d * scale, depth + 1)])
    return bound, count


def origin_form(co, axis):
    other = [j for j in range(3) if j != axis]
    out = np.zeros((15, 7, 7), dtype=object)
    for k in np.ndindex(co.shape):
        if co[k]:
            assert sum(k) >= 4
            out[sum(k) - 4, k[other[0]], k[other[1]]] += co[k]
    return out


def inertia(tilt, w):
    # At (pi,pi,pi) each spatial axis has nontrivial phase.
    removed = (2, 4, 8, 1 if w == -1 else 9)
    kept = [i for i, m in enumerate(MASKS) if m not in removed]
    a = fmpq_mat(10, 10)
    for (i, j, k), v in symbol(tilt).items():
        if i in kept and j in kept:
            a[kept.index(i), kept.index(j)] += (
                v * (-1 if sum(k[:3]) % 2 else 1) * Q(w) ** k[3]
            )
    assert a == a.transpose() and a.det()
    # All roots real. Descartes variations for p(-x) count exactly the negatives.
    signs = [
        (1 if c > 0 else -1) * (-1 if i % 2 else 1)
        for i, c in enumerate(a.charpoly().coeffs())
        if c
    ]
    return sum(x != y for x, y in zip(signs, signs[1:]))


@lru_cache(maxsize=2)
def certificate(tilt):
    report = {}
    for w in (1, -1):
        least = None
        leaves = 0
        for chart in SIGNS:
            base, den = power_form(tilt, w, chart)
            for octant in SIGNS:
                co = base.copy()
                for axis, sg in enumerate(octant):
                    if sg < 0:
                        v = np.moveaxis(co, axis, 0)
                        v[1::2] *= -1
                forms = (
                    [origin_form(co, axis) for axis in range(3)]
                    if w == 1 and chart == (1, 1, 1)
                    else [co]
                )
                for form in forms:
                    lower, count = hull(*bernstein(form, den))
                    least = lower if least is None else min(least, lower)
                    leaves += count
        report[w] = dict(
            lower=str(least), leaves=leaves, negative_inertia=inertia(tilt, w)
        )
    assert report[1]["negative_inertia"] - report[-1]["negative_inertia"] == 2
    return dict(
        tilt=tilt,
        endpoints=report,
        least_positive_bound=float(min(F(v["lower"]) for v in report.values())),
        origin=True,
    )


if __name__ == "__main__":
    import json

    print(json.dumps([certificate(t) for t in (1, -1)], indent=2))
