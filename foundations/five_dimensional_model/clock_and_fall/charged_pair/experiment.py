"""Reconstruct the synthetic clock records under two changes of assumptions."""

import json
from math import asinh, atan, exp, expm1, fsum, hypot, log, log1p, sqrt
from socket import gethostname
import sys


def target():
    """Forward records for u=1/4, s=1 s, b=sqrt(15), no quadrature."""
    b = sqrt(15)
    return 17 / 20, 1.6 * (b + asinh(b) / 2 + atan(b) / 16), b / 289, 16 / 125


def match(h, r, t):
    """Single pair, k=1. Fit R and T only."""
    if not 0 < h < r < 1 or t <= 0:
        raise ValueError("outside the positive finite pair")
    b = sqrt(1 - h * h) / h
    u = (1 - r) / (r - h)
    j = b + 2 * u * asinh(b) + u * u * atan(b)
    s = t * (1 + u) / (2 * j)
    return dict(
        b=b,
        u=u,
        s=s,
        a=u * b * h**3 / (s * (1 + u * h) ** 2),
        tide=u / (s * s * (1 + u) ** 3),
    )


def profile(b, r, d, p, k, n):
    """Return w, optical integral I and dimensionless acceleration times T.

    Evaluate the normalized profile even at the infinite-strength endpoint.
    n equal intervals for composite Simpson quadrature.
    """
    h, l = 1 / hypot(1, b), 1 / hypot(1, b / d)
    drop = (1 - p) * (1 - h) + p * (1 - l)
    w = (-expm1(k * log(r)) / k if k else -log(r)) / drop

    def square(i):
        z = b * (i / n)
        f = (1 - p) * (1 - 1 / hypot(1, z)) + p * (1 - 1 / hypot(1, z / d))
        if k == 1:
            return (1 - w * f) ** 2
        return exp(2 * log1p(-k * w * f) / k if k else -2 * w * f)

    integral = (
        1 + r * r + fsum((4 if i % 2 else 2) * square(i) for i in range(1, n))
    ) / (3 * n)
    slope = (1 - p) * h * (1 - h * h) + p * l * (1 - l * l)
    return w, integral, 2 * integral * w * slope / r ** (1 + k)


def recover(r, t, a, d, p, k, n):
    """Find one finite match. Uniqueness is established only for the simple pair."""
    if not (
        0 < r < 1
        and t > 0
        and a > 0
        and d >= 1
        and 0 <= p <= 1
        and k >= 0
        and n > 0
        and n % 2 == 0
    ):
        raise ValueError("outside the scan domain")

    # Start on the weak side. A second pair can make the slope nonmonotone.
    def sample(b):
        return profile(b, r, d, p, k, n)

    hi = 1.0
    while hi < 1e5:
        w, _, pred = sample(hi)
        if k * w < 1 and pred < a * t:
            break
        hi *= 2
    else:
        raise ValueError("no weak-side bracket")
    lo = hi
    while lo > 1e-5:
        lo *= 0.90
        w, _, pred = sample(lo)
        if k * w >= 1 or pred >= a * t:
            break
        hi = lo
    else:
        raise ValueError("no crossing in scan")
    for _ in range(48):
        b = (hi + lo) / 2
        w, integral, pred = sample(b)
        if k * w >= 1 or pred >= a * t:
            lo = b
        else:
            hi = b
    b = hi
    w, integral, pred = sample(b)
    if k * w >= 1 or abs(pred - a * t) > 1e-11:
        raise ValueError("no finite crossing bracketed")
    u = w / (1 - k * w)
    central = exp(-log1p(-k * w) / k if k else w)
    s = t / (2 * b * central * integral)
    tide = w * (1 - p + p / d**2) / (s * central) ** 2
    return dict(b=b, u=u, s=s, a=pred / t, tide=tide)


def scan(branch):
    r, t, a, tide = target()
    if branch == "geometry":
        settings = [(1 + i / 20, j / 40, 1) for i in range(0, 81) for j in range(41)]
    elif branch == "response":
        settings = [(1, 0, i / 512) for i in range(1025)]
    else:
        raise ValueError(branch)
    rows = []
    for d, p, k in settings:
        row = dict(d=d, p=p, k=k)
        try:
            rough = recover(r, t, a, d, p, k, 64)
            fine = recover(r, t, a, d, p, k, 256)
            w, integral, product = profile(fine["b"], r, d, p, k, 2048)
            row.update(
                **fine,
                tide_difference=fine["tide"] - tide,
                refinement={key: abs(fine[key] - rough[key]) for key in fine},
                echo_error=t * abs(1 - product / (fine["a"] * t)),
                product_error_over_T=abs(product / t - a)
            )
        except ValueError as err:
            row.update(failure=str(err))
        rows.append(row)
    return dict(host=gethostname(), branch=branch, target=target(), rows=rows)


if __name__ == "__main__":
    json.dump(scan(sys.argv[1]), sys.stdout, allow_nan=False)
