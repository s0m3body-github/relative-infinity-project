"""Finite-cell lower bounds for the difference between spin-work assumptions."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import brown as r

I = r.I
U = I.unit
HERE = Path(__file__).parent
BOUND = json.loads((HERE / "bound.json").read_bytes())
GRID = dict(tile=list(range(64)))
SOURCES = {
    **r.SOURCES,
    **{
        file: sha(HERE / file)
        for file in (
            "separation.py",
            "separation.md",
            "test_separation.py",
            "bound.json",
        )
    },
}
N = (8, 16, 32)
MATERIAL = ("577", "581", "582", "common")
WIDTHS = (F(0), F(1, 4), F(1, 2), F(3, 4), F(9, 10), F(1))
TIMES = {
    key: I(F(r.c.orbits.load(key)[3])) for key in ("577", "581", "582", "secondary")
}
OSTAR = 2 * r.PI / F(r.P)
SOLAR = F(r.EC.T_SUN)
RS = F(695700000, 299792458)


def root3(n):
    if n < 0:
        raise ValueError(n)
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            if not x**3 <= n < (x + 1) ** 3:
                raise ArithmeticError("cube root")
            return x
        x = y


def cbrt(x):
    a, b = x.a * U * U, x.b * U * U
    h = root3(b)
    return I.raw(root3(a), h + int(h**3 < b))


K = cbrt(OSTAR * OSTAR / SOLAR)
SPIN = F(3, 5) * RS * RS * K * K
W = [I(w) for w in WIDTHS]


def endpoint(t, n):
    x = I.raw(t, t)
    x = x * x
    v = I(1)
    for k in range(n, 2, -2):
        v = 1 - v * x / (k * (k - 1))
    return v * x / 2


def loss(t):
    far = max(abs(t.a), abs(t.b))
    if far > 2 * U:
        raise ValueError("angle beyond the proved range")
    near = 0 if t.a <= 0 <= t.b else min(abs(t.a), abs(t.b))
    return I.raw(max(0, endpoint(near, 12).a), endpoint(far, 14).b)


def ratio(x, y):
    # y/(x+y) increases with y and decreases with x.
    if not 0 < x.a <= x.b < y.a:
        raise ArithmeticError("mass ordering")
    return I.raw(U * y.a // (x.b + y.a), -((-U * y.b) // (x.a + y.b)))


def angle(mass, radius, clock):
    return (
        2
        * OSTAR
        * TIMES[clock]
        * (radius * radius * radius * (RS**3) / (SOLAR * mass)).sqrt()
    )


def mass_terms(x, y):
    t = ratio(x, y)
    # t(1-t) decreases on this half of the unit interval.
    cross = I.raw(t.b * (U - t.b) // U, -((-t.a * (U - t.a)) // U))
    return t, 1 - t, cross, SPIN * cbrt(x + y)


def bounds(terms, aa, hh, u, v, du, dv):
    alpha, beta, cross, factor = terms
    f = factor * (aa + hh)
    deficit = (3 * (alpha * du + beta * dv) + cross * loss(u - v)) / 8
    if not 0 < deficit.a <= deficit.b < U or not 0 < f.a <= f.b < U:
        raise ArithmeticError("power or feedback")
    # p and f both increase Q and decrease the required spin separation.
    p = U - deficit.a
    b = f.b
    den = p * b
    rmin = U * deficit.a * (U - b) // den
    upper = [p - ((-p * w.b * b) // (U * (U - b))) for w in W]
    return [rmin, *upper], f, 1 - deficit


def point_check(state):
    x, y, a, h = [I(F(float(t))) for t in state]
    v = angle(y, h, "secondary")
    for mat in MATERIAL:
        key, other = r.b.MATERIAL[mat]
        if other != "secondary":
            raise ValueError("secondary response")
        u = angle(x, a, key)
        vals, f, p = bounds(
            mass_terms(x, y), a * a / y, h * h / x, u, v, loss(u), loss(v)
        )
        _, p0, f0, _ = r.vector(np.array([[*state, 84.4]]), mat)
        for actual, interval in ((f0[0], f), (p0[0], p)):
            if (
                not float(interval.low) - 2.0e-12
                <= actual
                <= float(interval.high) + 2.0e-12
            ):
                raise ArithmeticError("dimensional comparison")
        ratio0 = (1 - p0[0]) * (1 - f0[0]) / (p0[0] * f0[0])
        if vals[0] / U > ratio0 + 1.0e-10:
            raise ArithmeticError("spin bound sign")
        for w, q in zip(WIDTHS, vals[1:]):
            if q / U + 1.0e-12 < p0[0] * (1 + float(w) * f0[0] / (1 - f0[0])):
                raise ArithmeticError("ratio bound sign")


def cells(j, n, start=0, end=None):
    v, e = map(lambda z: F(str(z)), r.BOX[j])

    def edge(k):
        return v - 2 * e + 4 * e * k / n

    return [I(edge(i), edge(i + 1)) for i in range(start, n if end is None else end)]


def combine(q, h):
    return [min(q[0], h[0]), *[max(a, b) for a, b in zip(q[1:], h[1:], strict=True)]]


def tile(n, index):
    i, j = divmod(index, 8)
    width = n // 8
    xs = cells(0, n, i * width, (i + 1) * width)
    ys = cells(1, n, j * width, (j + 1) * width)
    aa, hh = cells(2, n), cells(3, n)
    out = {}
    count = 0
    for x, y in product(xs, ys):
        terms = mass_terms(x, y)
        small = []
        for h in hh:
            v = angle(y, h, "secondary")
            small.append((h * h / x, v, loss(v)))
        for a in aa:
            ar = a * a / y
            for mat in MATERIAL:
                u = angle(x, a, r.b.MATERIAL[mat][0])
                du = loss(u)
                for hr, v, dv in small:
                    vals, _, _ = bounds(terms, ar, hr, u, v, du, dv)
                    out[mat] = combine(out[mat], vals) if mat in out else vals
                    count += 1
    if count != len(MATERIAL) * width * width * n * n:
        raise ArithmeticError("cell count")
    return dict(per_response=count // len(MATERIAL), limits=out)


def record(index):
    i, j = divmod(index, 8)
    point_check(
        [
            float((x.low + x.high) / 2)
            for x in (cells(0, 8)[i], cells(1, 8)[j], cells(2, 1)[0], cells(3, 1)[0])
        ]
    )
    rows = {str(n): tile(n, index) for n in N}
    for low, high in zip(N, N[1:]):
        for key in MATERIAL:
            a, b = (rows[str(n)]["limits"][key] for n in (low, high))
            if combine(a, b) != a:
                raise ArithmeticError("refined enclosure grew")
    return rows


def results():
    tests = unittest.defaultTestLoader.loadTestsFromName(
        __package__ + ".test_separation"
    )
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise ArithmeticError("control")
    packets, ids = collect("j0651-spin-tile", GRID, lambda q: q["sources"] == SOURCES)
    table = {}
    for n in N:
        rows = [v["row"][str(n)] for v in packets.values()]
        if any(z["per_response"] != n**4 // 64 for z in rows):
            raise ArithmeticError("incomplete coverage")
        table[str(n)] = {}
        for mat in MATERIAL:
            total = rows[0]["limits"][mat]
            for z in rows[1:]:
                total = combine(total, z["limits"][mat])
            by_width = {}
            for w, q in zip(WIDTHS, total[1:], strict=True):
                frac = max(F(0), F(U - q, U + q))
                by_width[str(w)] = dict(
                    upper=q / U,
                    relative=float(frac),
                    absolute=float(frac * F(BOUND["target"])),
                )
            table[str(n)][mat] = dict(
                cells=n**4, dyadic96=total, spin_lower=total[0] / U, widths=by_width
            )
    return dict(inputs=ids, sources=SOURCES, unit=U, table=table)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        index = int(sys.argv[1])
        evidence(
            "reading",
            dict(parameters=dict(tile=index), sources=SOURCES, row=record(index)),
        )
    else:
        evidence("summary", results())
    verdict("diagnostic")
