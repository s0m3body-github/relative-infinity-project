"""Finite angular algebra for two electrons, with Condon–Shortley spherical harmonics."""

from fractions import Fraction as F
from functools import cache
from math import factorial as fac, sqrt, pi


def sign(n):
    return -1 if n % 2 else 1


def triangle(a, b, c):
    return abs(a - b) <= c <= a + b


@cache
def three_j(a, b, c, m, n, p):
    if m + n + p or not triangle(a, b, c) or abs(m) > a or abs(n) > b or abs(p) > c:
        return 0.0
    lo = max(0, b - c - m, a + n - c)
    hi = min(a + b - c, a - m, b + n)
    if lo > hi:
        return 0.0
    pref = F(fac(a + b - c) * fac(a - b + c) * fac(-a + b + c), fac(a + b + c + 1))
    for j, k in ((a, m), (b, n), (c, p)):
        pref *= fac(j - k) * fac(j + k)
    total = sum(
        F(
            sign(z),
            fac(z)
            * fac(a + b - c - z)
            * fac(a - m - z)
            * fac(b + n - z)
            * fac(c - b + m + z)
            * fac(c - a - n + z),
        )
        for z in range(lo, hi + 1)
    )
    return sign(a - b - p) * (1 if total >= 0 else -1) * sqrt(float(pref * total**2))


@cache
def cg(a, m, b, n, L):
    return sign(a - b + m + n) * sqrt(2 * L + 1) * three_j(a, b, L, m, n, -m - n)


@cache
def reduced(a, b, k):
    return sign(a) * sqrt((2 * a + 1) * (2 * b + 1)) * three_j(a, k, b, 0, 0, 0)


@cache
def six_j(a, b, c, d, e, f):
    triangles = [(a, b, c), (a, e, f), (d, b, f), (d, e, c)]
    if not all(triangle(*t) for t in triangles):
        return 0.0
    pref = F(1)
    for i, j, k in triangles:
        pref *= F(fac(i + j - k) * fac(i - j + k) * fac(j + k - i), fac(i + j + k + 1))
    low = [sum(t) for t in triangles]
    high = [a + b + d + e, a + c + d + f, b + c + e + f]
    zsum = F(0)
    for z in range(max(low), min(high) + 1):
        den = 1
        for v in low:
            den *= fac(z - v)
        for v in high:
            den *= fac(v - z)
        zsum += F(sign(z) * fac(z + 1), den)
    return (1 if zsum >= 0 else -1) * sqrt(float(pref * zsum * zsum))


@cache
def coulomb(a, i, b, j, L, k):
    """<(a i)LM | P_k(n1.n2) | (b j)LM>."""
    return (
        sign(i + b + L) * six_j(a, i, L, j, b, k) * reduced(a, b, k) * reduced(i, j, k)
    )


def multipoles(a, i, b, j):
    return (
        range(max(abs(a - b), abs(i - j)), min(a + b, i + j) + 1, 2)
        if (a + b - i - j) % 2 == 0
        else ()
    )


def harmonic(l, m, x):
    """Real value of Y_lm(theta,0). Associated Legendre recurrence."""
    a = abs(m)
    if a > l:
        return 0.0
    v = 1.0
    for k in range(1, a + 1):
        v *= -(2 * k - 1) * sqrt(max(0.0, 1 - x * x))
    prev = 0.0
    for k in range(a + 1, l + 1):
        prev, v = v, ((2 * k - 1) * x * v - (k + a - 1) * prev) / (k - a)
    return (
        (sign(a) if m < 0 else 1)
        * sqrt((2 * l + 1) * fac(l - a) / (4 * pi * fac(l + a)))
        * v
    )
