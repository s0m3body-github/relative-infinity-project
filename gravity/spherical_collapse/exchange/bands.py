"""Autonomous propagation on the same contacts when all hoppings stay enabled."""

from fractions import Fraction as F
from itertools import zip_longest

from gravity.orbits.finite_frame_dragging import cos_bounds
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational

from .contacts import edge_histogram
from .rays import MIRROR, STATION, integrated


def _weights(cycle, f):
    edge_histogram(cycle)
    if len(cycle) % 2 or not 0 < f <= 1:
        raise ValueError("Use an even period and positive rate at most one.")
    return [1 / (f * f) if bit else F(1) for bit in cycle]


def speed(cycle, f):
    weights = _weights(cycle, rational(f))
    m = len(cycle) // 2
    return I(m * m / (sum(weights[::2]) * sum(weights[1::2]))).sqrt()


def _trace(cycle, f):
    """Coefficients of the signed trace of the full period transfer matrix."""

    def row(current, prior, weight):
        return [
            weight * a - b for a, b in zip_longest([0, *current], prior, fillvalue=0)
        ]

    a, b, c, d = [1], [0], [0], [1]
    for w in _weights(cycle, f):
        a, b, c, d = row(a, c, w), row(b, d, w), a, b
    sign = (-1) ** (len(cycle) // 2)
    return [sign * (x + y) for x, y in zip_longest(a, d, fillvalue=0)]


def secant(cycle, f, q):
    """Enclose the band frequency per phase offset for tan(offset/2)=q, in flat speed units."""
    f, q = map(rational, (f, q))
    if not 0 < q < F(1, 10):
        raise ValueError("Use a positive long-wave phase offset.")
    poly = _trace(cycle, f)
    low, high = F(0), 4 * q
    target = 2 * (1 - q * q) / (1 + q * q)

    def trace_at(x):
        result = F(0)
        for coeff in reversed(poly):
            result = result * x + coeff
        return result

    remainder = sum(k * abs(c) * high ** (k - 2) for k, c in enumerate(poly) if k >= 3)
    if not (
        poly[0] == 2
        and poly[1] == 0
        and remainder < -2 * poly[2]
        and trace_at(high) < target
    ):
        raise ArithmeticError("Use a smaller offset to isolate the first band root.")
    for _ in range(64):
        mid = (low + high) / 2
        if trace_at(mid) > target:
            low = mid
        else:
            high = mid
    # q-q³/3 <= atan(q) <= q; unloaded speed is 2 g h.
    return len(cycle) * I(low, high) / (4 * I(q - q**3 / 3, q))


def _parity_product(cycle):
    edge_histogram(cycle)
    if len(cycle) % 2 or 2 * sum(cycle) != len(cycle):
        raise ValueError("Use a half-filled even ring.")
    m = len(cycle) // 2
    return F(sum(cycle[::2]) * sum(cycle[1::2]), m * m)


def area_radius_infimum(cycle):
    """Infimum of the measured angular radius throughout the open exterior."""
    k = _parity_product(cycle)
    if not k:
        return I(1)
    low, high = F(1), F(2)
    for _ in range(72):
        mid = (low + high) / 2
        if 2 * mid * (mid - 1) ** 2 < k:
            low = mid
        else:
            high = mid
    r = I(low, high)
    return (r * r + k * r / (r - 1)).sqrt()


def critical_curve(cycle):
    """Spherical critical impact parameter with the group-velocity circumference."""
    k = _parity_product(cycle)
    low, high = F(3, 2), F(2)
    if k:
        # b² has negative slope below 3/2. Above it the numerator of its
        # derivative changes sign where r(2r-3)(r-1) first reaches 2k.
        for _ in range(80):
            mid = (low + high) / 2
            if mid * (2 * mid - 3) * (mid - 1) < 2 * k:
                low = mid
            else:
                high = mid
    else:
        high = low
    r = I(low, high)
    area_squared = r * r + k * r / (r - 1)
    impact_squared = area_squared * r / (r - 1)
    return (
        r,
        area_squared.sqrt(),
        impact_squared.sqrt(),
        (4 * impact_squared / 27).sqrt() - 1,
    )


def radial_phase_check(pairs, k):
    """Bound transfer-matrix error on the varying radial load, in flat speed units."""
    if not isinstance(pairs, int) or pairs < 1:
        raise ValueError("Use a positive number of pairs.")
    k = rational(k)
    h = (STATION - MIRROR) / (2 * pairs)
    phase = k * (integrated(STATION, 128) - integrated(MIRROR, 128))
    if not 0 < phase.low <= phase.high < 1:
        raise ValueError(
            "This numerical cosine and sine check uses a phase between zero and one radian."
        )
    max_weight = MIRROR / (MIRROR - 1)
    max_slope = 1 / (MIRROR - 1) ** 2
    eta = pairs * h * h * (6 * k * k * max_weight**2 + 2 * k * max_slope)
    if eta >= 1:
        raise ValueError("Refine until the pair-product error bound closes.")
    energy = 2 * h * k
    a, b, c, d = I(1), I(0), I(0), I(1)
    for j in range(pairs):
        even = MIRROR + 2 * j * h
        odd = even + h
        left = I(energy * even / (even - 1))
        right = I(energy * odd / (odd - 1))
        top = 1 - left * right
        a, b, c, d = (
            top * a + right * c,
            top * b + right * d,
            c - left * a,
            d - left * b,
        )
    cosine = I(cos_bounds(phase.high, 10**24)[0], cos_bounds(phase.low, 10**24)[1])
    sine = (1 - cosine * cosine).sqrt()
    errors = (a - cosine, b - sine, c + sine, d - cosine)
    return max(max(abs(item.low), abs(item.high)) for item in errors), eta / (1 - eta)
