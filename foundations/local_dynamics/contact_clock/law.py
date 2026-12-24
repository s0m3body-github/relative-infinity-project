"""Stationary Hajduch trial with local transfers between supply and work."""

from fractions import Fraction as Q

from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.field_analysis import solve


def rate(load, rule="transfer"):
    u = rational(load)
    if not -2 < u <= 2:
        raise ValueError("The calibrated contact interval is -2 < u <= 2")
    if rule == "transfer":
        return (2 - u) / (2 + u)
    if rule == "two checks":
        return (1 - u / 2) ** 2
    raise ValueError("Use transfer or two checks")


def active(load, rule="transfer"):
    """Negative derivative of the material work per unit rest energy."""
    u = rational(load)
    if not -2 < u <= 2:
        raise ValueError("The calibrated contact interval is -2 < u <= 2")
    if rule == "transfer":
        return 4 / (2 + u) ** 2
    if rule == "two checks":
        return 1 - u / 2
    raise ValueError("Use transfer or two checks")


def derivatives(u, rule):
    """Value, first and second load derivative of the clock fraction."""
    u = rational(u)
    if rule == "transfer":
        return rate(u), -4 / (2 + u) ** 2, 8 / (2 + u) ** 3
    if rule == "two checks":
        return rate(u, rule), -(1 - u / 2), Q(1, 2)
    raise ValueError("Unknown material law")


def combine(u, v):
    """Signed load of two calibrated count ratios in succession."""
    u, v = rational(u), rational(v)
    if max(abs(u), abs(v)) >= 2:
        raise ValueError("Composition needs two running clocks")
    return (u + v) / (1 + u * v / 4)


def root(strength, rule="transfer"):
    """Outward enclosure of the source load, u = strength * active(u)."""
    s = rational(strength)
    if s < 0:
        raise ValueError("The source mass must be nonnegative")
    if rule == "two checks":
        u = s / (1 + s / 2)
        return u, u
    if rule != "transfer" or s > 8:
        raise ValueError("A transfer source requires 0 <= strength <= 8")
    if s in (0, 8):
        u = Q(0) if not s else Q(2)
        return u, u
    lo, hi = Q(0), min(s, Q(2))
    for _ in range(68):
        mid = (lo + hi) / 2
        if mid * (1 + mid / 2) ** 2 < s:
            lo = mid
        else:
            hi = mid
    return lo, hi


def load_ratio(strength, rule="transfer"):
    lo, hi = root(strength, rule)
    return rate(hi, rule), rate(lo, rule)


def resistance(links, source, boundary):
    """Empty-network response to unit injection with fixed zero boundary load."""
    links = list(links)
    if not boundary or source in boundary:
        raise ValueError("Use an interior source and a replenishing boundary")
    nodes = sorted({n for a, b, _ in links for n in (a, b)} - set(boundary))
    if source not in nodes:
        raise ValueError("Missing source site")
    ix = {s: i for i, s in enumerate(nodes)}
    mat = [[Q(0) for _ in nodes] for _ in nodes]
    for a, b, c in links:
        c = rational(c)
        if c <= 0 or a == b:
            raise ValueError("Use positive link conductances between distinct sites")
        for i, j in ((a, b), (b, a)):
            if i in ix:
                mat[ix[i]][ix[i]] += c
                if j in ix:
                    mat[ix[i]][ix[j]] -= c
    return solve(mat, [[Q(i == source)] for i in nodes])[ix[source]][0]


def shell(inner, outer):
    a, b = map(rational, (inner, outer))
    if not 0 < a < b:
        raise ValueError("Supply shells need increasing positive radii")
    return a * b / (b - a)


def remote(inner, outer, radius, mass_length, rule="transfer"):
    a, b, r, mu = map(rational, (inner, outer, radius, mass_length))
    if not a <= r <= b:
        raise ValueError("Read the clock between source and boundary")
    c = shell(a, b)
    lo, hi = root(mu / c, rule)
    factor = c * (1 / r - 1 / b)
    return rate(hi * factor, rule), rate(lo * factor, rule)


def light_time(left, right, length, segments):
    """Cross a uniform tube in empty light-time units; bracket all further splits."""
    a, b, d = map(rational, (left, right, length))
    if (
        min(a, b) < 0
        or max(a, b) >= 2
        or d <= 0
        or type(segments) is not int
        or segments < 1
    ):
        raise ValueError("Use running clocks, positive length and at least one segment")
    du = (b - a) / segments
    rates = [rate(a + i * du) for i in range(segments + 1)]
    elapsed = d * sum(1 / (f * g) for f, g in zip(rates, rates[1:])) / segments
    error = 4 * d * du**2 / (3 * (2 - max(a, b)) ** 3)
    return elapsed, elapsed + error
