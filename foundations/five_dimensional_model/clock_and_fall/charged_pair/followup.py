"""Cross source and field changes. Check the tidal trace directly in 3D."""

import json
from math import dist, exp, fsum, log1p
from socket import gethostname
import sys
from .experiment import recover, target


def joint(k, p):
    r, t, a, tide = target()

    def at(d, n):
        return recover(r, t, a, d, p, k, n)

    lo, hi = 1.0, 2.0
    if not at(lo, 128)["tide"] < tide < at(hi, 128)["tide"]:
        raise ValueError("unbracketed midpoint reading")
    for _ in range(38):
        mid = (lo + hi) / 2
        if at(mid, 128)["tide"] > tide:
            hi = mid
        else:
            lo = mid
    d = (lo + hi) / 2
    fine = at(d, 1024)
    return dict(
        k=k, p=p, d=d, **fine, bracket=[lo, hi], tide_difference=fine["tide"] - tide
    )


def local(k, point, step, share):
    """Finite differences of lapse and rulers. Directions x, y and z.

    The second pair is now on z at radius one. Time and distance in seconds
    and light seconds, respectively. Return diagonal components only.
    """

    def metric(xyz):
        g = fsum(
            weight / dist(xyz, source)
            for sign in (-1, 1)
            for weight, source in (
                ((1 - share) / 2, (sign, 0, 0)),
                (share / 2, (0, 0, sign)),
            )
        )
        ruler = exp(log1p(k * g / 4) / k if k else g / 4)
        return 1 / ruler, ruler

    n, h = metric(point)
    dn, dh, d2 = [], [], []
    for i in range(3):
        plus, minus = list(point), list(point)
        plus[i] += step
        minus[i] -= step
        np, hp = metric(plus)
        nm, hm = metric(minus)
        dn.append((np - nm) / (2 * step))
        dh.append((hp - hm) / (2 * step))
        d2.append(((np - n) + (nm - n)) / step**2)
    dot = fsum(x * y for x, y in zip(dn, dh))
    tides = [(nn + (dot - 2 * x * y) / h) / (n * h * h) for nn, x, y in zip(d2, dn, dh)]
    a2 = fsum(x * x for x in dn) / (n * h) ** 2
    return dict(tides=tides, a2=a2, trace_ratio=fsum(tides) / a2 if a2 else None)


def run(branch):
    rows = []
    if branch == "joint":
        for i in range(8):
            for j in range(1, 10):
                k, p = i / 8, j / 10
                try:
                    rows.append(joint(k, p))
                except ValueError as err:
                    rows.append(dict(k=k, p=p, failure=str(err)))
    elif branch == "trace":
        for i in range(65):
            for j in range(11):
                for point in [
                    (0, 2, 0),
                    (0.25, 0.5, -0.1),
                    (0.1, 1.0, 0.3),
                    (-0.3, 0.7, 0.25),
                ]:
                    k, share = i / 32, j / 10
                    estimates = [
                        local(k, point, step, share)["trace_ratio"]
                        for step in (0.004, 0.002, 0.001)
                    ]
                    rows.append(
                        dict(k=k, share=share, point=point, estimates=estimates)
                    )
    else:
        raise ValueError(branch)
    return dict(host=gethostname(), branch=branch, rows=rows)


if __name__ == "__main__":
    json.dump(run(sys.argv[1]), sys.stdout, allow_nan=False)
