"""Finite two-contact source work and eccentric-orbit harmonic power."""

from fractions import Fraction as F
from functools import cache
from math import factorial, fsum, pi, sin

from gravity.spherical_collapse.exterior.interval import I
from ..exchange import dot, eccentric_numerator


def stored(history):
    """Energy per time step between contacts, summed over the two independent shears."""
    return sum((F(dot(v, v), 4) for v in history), F(0))


def step(history, current):
    current = tuple(map(F, current))
    if len(current) != 2 or any(len(v) != 2 for v in history):
        raise ValueError("Supply the two source shear components at every tick")
    if not history:
        flux = dot(current, current)
        return [], flux, flux
    outgoing = tuple((u + v) / 2 for u, v in zip(current, history[0], strict=True))
    return [*history[1:], current], dot(current, outgoing), dot(outgoing, outgoing)


def square(x):
    low = 0 if x.a <= 0 <= x.b else min(x.a**2, x.b**2)
    high = max(x.a**2, x.b**2)
    return I.raw(low // I.unit, -(-high // I.unit))


@cache
def bessel(order, x):
    """J_order(x) with outward dyadic arithmetic and an alternating tail."""
    if order < 0:
        return (-1 if order % 2 else 1) * bessel(-order, x)
    term = I((x / 2) ** order / factorial(order))
    total = term
    x2 = I(x * x / 4)
    for k in range(1, 200):
        denom = k * (order + k)
        term = -term * x2 / denom
        if x2.high < denom and max(abs(term.a), abs(term.b)) < I.unit // 10**24:
            return total.hull(total + term)
        total += term
    raise ArithmeticError("Bessel series outside the study's finite work budget")


def line_weight(n, e, de=F(0)):
    """Bound the normalized Peters–Mathews harmonic across [e-de,e+de]."""
    x = n * e
    er = I(max(0, e - de), e + de)
    if not 0 <= er.low <= er.high < 1:
        raise ValueError("Use a bound nonnegative eccentricity interval")

    def component(m):
        value = bessel(m, x)
        if not de:
            return value
        h = n * de
        # The integral for integer-order J has every real derivative bounded by one.
        deriv = (bessel(m - 1, x) - bessel(m + 1, x)) / 2
        second = (bessel(m - 2, x) - 2 * value + bessel(m + 2, x)) / 4
        return (
            value
            + I(-h, h) * deriv
            + I(0, h * h / 2) * second
            + I(-(h**3) / 6, h**3 / 6)
        )

    a, b, j, c, d = (component(m) for m in range(n - 2, n + 3))
    xterm = a - 2 * er * b + 2 * j / n + 2 * er * c - d
    yterm = a - 2 * j + d
    den = 1 - square(er)
    g = (square(xterm) + den * square(yterm) + 4 * square(j) / (3 * n * n)) * n**4 / 32
    poly = I(eccentric_numerator(er.low), eccentric_numerator(er.high))
    return g * den * den * den * den.sqrt() / poly


@cache
def weights(eccentricity, error="0"):
    """Guaranteed lower weights and an upper bound on all unassigned power."""
    e, de = F(eccentricity), F(error)
    if de < 0 or e < 0 or e + de >= 1:
        raise ValueError("Invalid eccentricity or uncertainty")
    if e == 0 and de == 0:
        return (0.0, 1.0), 0.0
    if e > F(2, 3):
        raise ValueError("The fixed harmonic budget covers this study up to e=2/3")
    result = []
    center = I(0)
    for n in range(1, 121):
        w = line_weight(n, e)
        center += w
        low = line_weight(n, e, de).low if de else w.low
        # Round the conversion to binary64 down, including a possible zero.
        result.append(max(0.0, float(low) * (1 - 2e-16)))
        if center.low > 1 - F(1, 10**12):
            break
    else:
        raise ArithmeticError("Unassigned central harmonic power exceeds the budget")
    missing = min(1.0, max(0.0, 1 - fsum(result)) + 4e-16)
    return tuple(result), missing


def transmission(
    eccentricity, period, delay, *, e_error="0", period_error=0.0, delay_error=0.0
):
    """Enclose transmitted power including omitted frequencies and input widths, in seconds."""
    if period <= period_error or min(delay, delay_error, period_error) < 0:
        raise ValueError("Use positive period and nonnegative time and errors")
    if delay == 0 and delay_error == 0:
        return 1.0, 1.0
    ws, _ = weights(eccentricity, e_error)
    phase = pi * delay / period
    width = pi * (delay_error + delay * period_error / period) / (period - period_error)
    transmitted, lost = [], []
    for n, w in enumerate(ws, 1):
        loss = sin(n * phase) ** 2
        # |d sin²(x)/dx| <= 1. Include roundoff in the unreduced angle.
        err = n * width + 4e-15 * (1 + abs(n * phase))
        transmitted.append(w * max(0.0, 1 - loss - err))
        lost.append(w * max(0.0, loss - err))
    return max(0.0, fsum(transmitted) - 5e-16), min(1.0, 1 - fsum(lost) + 5e-16)
