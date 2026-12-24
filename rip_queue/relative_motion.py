"""Hydride trial for a finite-range perturbation to relative electron motion."""

from functools import lru_cache
from math import factorial
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.special import roots_legendre, roots_laguerre
from . import pair_affinity as old
from .data import save

ROOT = Path("build/brain-compute/relative-cafd293")


def basis():
    initial = [tuple(map(float, v)) for v in old.BASIS]
    pairs = [
        (1, 0.25),
        (1.2, 0.35),
        (1.7, 0.8),
        (2.6, 0.6),
        (1, 0.6),
        (3, 1.3),
        (1.8, 1.1),
        (1.2, 0.7),
        (5, 0.5),
        (6, 2.0),
        (2.5, 2.1),
        (1.5, 0.25),
        (1.1, 1.0),
        (1, 0.4),
        (1, 0.75),
        (1.4, 0.4),
        (1.0, 0.28),
        (0.9, 0.6),
    ]
    return initial + [
        (a, b, c) for a, b in pairs for c in (-0.16, 0.0, 0.22, 0.85, 2.0, 5.0, 12.0)
    ]


def coulomb(left, right):
    # Avoid sharing cached rational moments with the approximate eigensolver.
    a, b, c = left
    A, B, C = right
    rr = old.rates(left, right)

    def I(i, j, k):
        return old.integral.__wrapped__(rr, i, j, k)

    n = I(1, 1, 1)
    t = (
        (a * A + b * B + 2 * c * C) * n
        + (a * C + c * A) * (I(2, 1, 0) - I(0, 3, 0) + I(0, 1, 2)) / 2
        + (b * C + c * B) * (I(1, 2, 0) - I(3, 0, 0) + I(1, 0, 2)) / 2
    ) / 2
    return n, t - I(0, 1, 1) - I(1, 0, 1) + I(1, 1, 0)


def overlap(left, right):
    return coulomb(left, right)[0]


def matrices(n):
    q = basis()[:n]
    return (
        2
        * np.array(
            [
                [np.sum([coulomb(i, t) for t in old.symmetric(j)], 0) for i in q]
                for j in q
            ]
        )
    ).T


def trial(n, h):
    v, z = eigh(n)
    keep = v > 1e-14 * v[-1]
    b = z[:, keep] / np.sqrt(v[keep])
    _, w = eigh(b.T @ h @ b, subset_by_index=[0, 0])
    c = b @ w[:, 0]
    return c @ h @ c / (c @ n @ c), c


def energy(n, h):
    return trial(n, h)[0]


@lru_cache(maxsize=8)
def grid(radius):
    x, wx = roots_laguerre(4)
    if radius is None:
        y, wy = x, wx
        z, wz = x, wx
    else:
        z, wz = roots_legendre(28)
        y, wy = radius * (z + 1) / 2, wz * radius / 2
        z, wz = (z + 1) / 2, wz / 2
    return (*np.meshgrid(x, y, z, indexing="ij"), np.einsum("i,j,k->ijk", wx, wy, wz))


def element(left, right, radius):
    """Independent gradient quadrature. radius=None gives f=1 everywhere."""
    a, b, c = left
    A, B, C = right
    d, e, g = old.rates(left, right)
    x, y, z, w = grid(radius)
    if radius is None:
        y, z = y / e, z / g
        w = w / (e * g)
    else:
        u = y
        y, z = u * z, u * (1 - z)
        w = w * u * (1 - u / radius) ** 2 * np.exp(-e * y - g * z)
    r, s, u = x / d + y, x / d + z, y + z
    cost = (
        a * A
        + b * B
        + 4 * c * C
        - (a * B + b * A) * (r * r + s * s - u * u) / (2 * r * s)
        + (a * C + c * A) * (r * r - s * s + u * u) / (r * u)
        + (b * C + c * B) * (s * s - r * r + u * u) / (s * u)
    )
    return np.sum(w * r * s * u * cost) / (4 * d)


def operator(n, radius):
    q = basis()[:n]
    return 2 * np.array(
        [[sum(element(i, t, radius) for t in old.symmetric(j)) for i in q] for j in q]
    )


def forms(left, right, radius):
    """Integrate two symmetrized exponential terms using interval arithmetic.

    Inputs are integer thousandths. x,y,z>=0, r=x+y, s=x+z, u=y+z.
    The measure is proportional to r*s*u. The common constant cancels.
    """
    from flint import arb

    X, Y, Z = old.rates(left, right)
    d, e, g = (arb(i) / 1000 for i in (X, Y, Z))
    a, b, c, A, B, C = (arb(i) / 1000 for i in (*left, *right))

    def moments(rate):
        tail = (-rate * radius).exp()
        m = [(1 - tail) / rate]
        for k in range(1, 7):
            m.append((k * m[-1] - radius**k * tail) / rate)
        return [m[k] - 2 * m[k + 1] / radius + m[k + 2] / radius**2 for k in range(5)]

    f, h = moments(e), moments(g)
    tri = {}
    for n in range(4):
        for j in range(n + 1):
            k = n - j
            if Y == Z:
                entry = f[n + 1] / factorial(n + 1)
            else:
                # The table already divides by j! k!.
                entry = (
                    (h[k] / factorial(k) if j == 0 else tri[j - 1, k])
                    - (f[j] / factorial(j) if k == 0 else tri[j, k - 1])
                ) / (e - g)
            tri[j, k] = entry

    def I(i, j, k, taper=False):
        return sum(
            v / d ** (p + 1) * (tri[q, r] if taper else 1 / e ** (q + 1) / g ** (r + 1))
            for p, q, r, v in old.monomials(i, j, k)
        )

    def kinetic(taper):
        def m(i, j, k):
            return I(i, j, k, taper)

        n = m(1, 1, 1)
        u = (a * C + c * A) * (m(2, 1, 0) - m(0, 3, 0) + m(0, 1, 2))
        v = (b * C + c * B) * (m(1, 2, 0) - m(3, 0, 0) + m(1, 0, 2))
        if taper:
            w = (a * B + b * A) * (m(2, 0, 1) + m(0, 2, 1) - m(0, 0, 3))
            return ((a * A + b * B + 4 * c * C) * n - w / 2 + u + v) / 4
        return ((a * A + b * B + 2 * c * C) * n + (u + v) / 2) / 2

    return (
        I(1, 1, 1),
        kinetic(False) - I(0, 1, 1) - I(1, 0, 1) + I(1, 1, 0),
        kinetic(True),
    )


def certified_trial(integers, radius):
    from flint import arb, ctx

    with ctx.workprec(176):
        q = [tuple(round(1000 * v) for v in row) for row in basis()[: len(integers)]]
        total = [arb(0)] * 3
        for i, left in enumerate(q):
            for j in range(i + 1):
                coef = arb(integers[i]) * integers[j] * (2 if i == j else 4)
                for right in old.symmetric(q[j]):
                    for k, v in enumerate(forms(left, right, arb(str(radius)))):
                        total[k] += coef * v
        n, h, t = total
        if not n > 0:
            raise ArithmeticError("Nonpositive norm")
        energy, cost = h / n, t / n
        if not energy > arb("-.5277511") or not cost > 0:
            raise ArithmeticError("Invalid trial")
        # Round conservatively and verify the direction with balls.
        energy_hi = float(energy) + 1e-12
        cost_lo = float(cost) - 1e-12
        if not (energy < arb(energy_hi) and cost > arb(cost_lo)):
            raise ArithmeticError("Insufficient precision")
        return dict(
            energy_upper=energy_hi,
            kinetic_lower=cost_lo,
            energy=str(energy),
            kinetic=str(cost),
            caps=[caps(energy_hi, cost_lo, v) for v in (0, 1, 10)],
        )


def caps(energy_hi, cost_lo, extra):
    """Outward upper limits to |eta| conditional on the fixed-proton controls."""
    from flint import arb

    gap = arb("0.0277509")
    err = arb(energy_hi) + arb("0.5277511")
    b = arb(cost_lo)
    c = 2 + 3 / gap
    up = (arb("0.37583") + extra) / arb("219474.63136")
    down = (arb("0.22689") + extra) / arb("219474.63136")
    neg = (err + down) / b
    lower = b.sqrt() - (c * err).sqrt()
    pos = None
    if lower > 0:
        diff = (1 - up / gap) * lower**2 - up * c
        if diff > 0:
            pos = up / diff

    def upper(x):
        if x is None:
            return None
        result = float(x) + 1e-12
        if not arb(result) > x:
            raise ArithmeticError("Inward bound")
        return result

    return dict(
        extra_cm=extra, negative_magnitude_upper=upper(neg), positive_upper=upper(pos)
    )


def born_limit(radius, magnitude):
    """Amplitude limit including exchange and the final to initial flux ratio."""
    from flint import arb, ctx
    from quantum.electron_current.collision_light.readout import HARTREE_EV

    with ctx.workprec(128):
        ki2 = arb("108.8") / arb(str(HARTREE_EV))
        kf2 = ki2 - arb(".75")
        ceiling = (
            arb(float(magnitude))
            * arb(str(radius)) ** 3
            / 30
            * ((ki2 + 1) * (kf2 + arb(".25"))).sqrt()
            * (kf2 / ki2).sqrt().sqrt()
        )
        upper = float(ceiling) + 1e-12
        if not arb(upper) > ceiling:
            raise ArithmeticError("Inward scattering limit")
        return upper


def run(size, radius):
    e, v = trial(*matrices(size))
    weights = [round(float(t) * 10**10) for t in v]
    row = certified_trial(weights, radius)
    if abs(row["energy_upper"] - e) > 1e-8:
        raise ArithmeticError("Rational weights changed energy")
    for cap in row["caps"]:
        cap["negative_born_upper"] = born_limit(
            radius, min(1, cap["negative_magnitude_upper"])
        )
        if cap["positive_upper"] is not None:
            cap["positive_born_upper"] = born_limit(radius, cap["positive_upper"])
    return dict(size=size, radius=radius, weights=weights, **row)


if __name__ == "__main__":
    import sys

    size = int(sys.argv[1])
    radius = float(sys.argv[2])
    save(Path(sys.argv[3]), run(size, radius))
