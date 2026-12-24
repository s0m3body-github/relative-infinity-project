"""Coaxial sources. Independent radar integration and rational angle bounds."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
import json
from math import comb
from socket import gethostname
import sys


def bounds(n, t):
    """Enclose the vertex minus gap ratio for equal round trips t in seconds."""
    Q = F(t) * F(2, 5)
    w = F(1, 5)
    if n < 4 or not 0 < Q <= F(1, 2):
        raise ValueError("the certificate requires n>=4 and 0<T<=1.25 s")
    an = F(comb(2 * n, n), 4**n)
    angular = 2 * an * Q**n / ((1 - Q**2) * (1 - Q**n))
    assert angular <= Q**2 / 4
    extra = w * (Q**2 / (4 * (1 - Q**2)) + angular)
    q_min = Q / (1 + 2 * extra / 3 + extra**2 / 5)
    loss = 2 * w * (1 + extra) * Q / ((n + 1) * (1 - Q) ** 2)
    assert loss < 1
    lower = w * (1 - loss) * 4 * an * q_min**n
    upper = w * 4 * an * Q**n / ((1 - Q**2) * (1 - Q ** (2 * n)))
    return lower, upper


def cosines(n):
    """cos(j pi/n) by successive half angles and reflection."""
    c = [D(1), D(0), D(-1)]
    while len(c) < n + 1:
        half = [((1 + x) / 2).sqrt() for x in c]
        c = half + [-x for x in half[-2::-1]]
    if n + 1 != len(c):
        raise ValueError("power of two required")
    return c + c[-2:0:-1]


def direct(n, t, steps):
    """Decimal point-source sum and Newton inversion of composite Simpson time."""
    if steps < 2 or steps % 2:
        raise ValueError("even integration count required")
    with localcontext() as ctx:
        ctx.prec = 64
        c = cosines(n)
        Q = D(t.numerator) * 2 / (D(t.denominator) * 5)

        def ray(angles):
            counts = [(x, angles.count(x)) for x in set(angles)]

            def ratio(q):
                common = 1 + q * q
                return (
                    4 + sum(m / (common - 2 * q * x).sqrt() for x, m in counts) / n
                ) / 5

            q = Q
            for _ in range(10):
                end = ratio(q)
                total = (
                    1
                    + end * end
                    + sum(
                        (4 if j % 2 else 2) * ratio(q * j / steps) ** 2
                        for j in range(1, steps)
                    )
                )
                diff = total * q / (3 * steps) - Q
                if abs(diff) < D("1e-49"):
                    return q, end
                q -= diff / end**2
            raise ArithmeticError("radar inversion failed")

        v, rv = ray(c[::2])
        g, rg = ray(c[1::2])
        return dict(vertex=float(v), gap=float(g), contrast=float(rv - rg))


def scan(branch):
    rows = []
    if branch == "rays":
        for n in (4, 8, 16, 32):
            for j in (25, 50, 100, 125):
                t = F(j, 100)
                rough = direct(n, t, 24)
                fine = direct(n, t, 96)
                rows.append(dict(n=n, centiseconds=j, **fine, rough=rough["contrast"]))
    elif branch == "limits":
        for n in range(4, 65):
            for j in range(1, 126):
                lo, hi = bounds(n, F(j, 100))
                rows.append(
                    dict(
                        n=n,
                        centiseconds=j,
                        lo=float(lo),
                        hi=float(hi),
                        resolved=lo > F(1, 10**18),
                        below=hi < F(1, 10**18),
                    )
                )
    else:
        raise ValueError(branch)
    return dict(host=gethostname(), branch=branch, rows=rows)


if __name__ == "__main__":
    json.dump(scan(sys.argv[1]), sys.stdout, allow_nan=False)
