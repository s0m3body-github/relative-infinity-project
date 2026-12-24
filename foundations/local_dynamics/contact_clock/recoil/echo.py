"""Matched physical separation, release from rest, and two retarded light legs."""

from fractions import Fraction as Q

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.budget_exchange.records import shell_path
from gravity.static_fields.finite_gravity import rational
from .pair import dot, triple, velocity, weight


def interface_force(
    speed, rule, radius, *, bands=None, length=8, radii=(1, 2), masses=(2, 1)
):
    """Signed force toward B per angular band of a sphere enclosing A, per unit G.

    The band coordinate is distance to B. The local traction on the outer
    subsystem has the opposite sign on the shared surface.
    """
    length, r = map(rational, (length, radius))
    inner, outer = map(rational, radii)
    m, n = map(rational, masses)
    if min(inner, outer, m, n) <= 0 or not inner < r < length - outer:
        raise ValueError(
            "The interface must enclose A and exclude B in source-free space"
        )
    low, high = length - r, length + r
    edges = [low, high] if bands is None else list(map(rational, bands))
    if (
        len(edges) < 2
        or (edges[0], edges[-1]) != (low, high)
        or any(a >= b for a, b in zip(edges, edges[1:]))
    ):
        raise ValueError("Angular bands must partition the allowed distances to B")
    v = velocity(speed)
    factor = weight(v, v, rule) * m * n / (4 * r * length**2)
    return tuple(
        factor * (b - a + (length**2 - r**2) * (1 / a - 1 / b))
        for a, b in zip(edges, edges[1:])
    )


def experiment(
    speed=(0, 0, 0),
    rule="relative",
    *,
    cuts=None,
    zero=0,
    length=8,
    radii=(1, 2),
    masses=(2, 1),
    axis=(1, 0, 0)
):
    """First derivatives at G=0 with c=1. The distance is fixed using local echo rods.

    'zero' is a common subtraction from the coefficient of potential. The two
    output momenta are at the same reception time, in the apparatus radar chart.
    """
    length, zero = rational(length), rational(zero)
    ra, rb = map(rational, radii)
    ma, mb = map(rational, masses)
    axis, speed = triple(axis), velocity(speed)
    if min(ra, rb, ma, mb) <= 0 or length <= ra + rb or dot(axis, axis) != 1:
        raise ValueError(
            "Use disjoint positive material shells and a unit light direction"
        )
    cuts = [Q(0), length] if cuts is None else list(map(rational, cuts))
    if (
        len(cuts) < 2
        or cuts[0] != 0
        or cuts[-1] != length
        or any(a >= b for a, b in zip(cuts, cuts[1:]))
    ):
        raise ValueError("Cuts must partition the release segment in spatial order")

    # Each source-free cut contributes a rational plus log of a rational.
    # Combine the log arguments before enclosure so partition choice cancels.
    path_low = path_high = -zero * length
    for radius, mass, path in [
        (ra, ma, cuts),
        (rb, mb, [length - x for x in reversed(cuts)]),
    ]:
        constant, argument = shell_path(radius, path)
        bounds = log_interval(argument, Q(1, 10**20))
        path_low += mass * (constant + bounds["low"])
        path_high += mass * (constant + bounds["high"])

    home_load = ma / ra + mb / length - zero
    gain = weight(speed, speed, rule)
    # In the apparatus chart n is the velocity reference of the force kernel.
    n = speed if rule == "external" else (Q(0),) * 3
    g2 = 1 / (1 - dot(n, n))
    source_factor = 2 * g2 - 1
    along = dot(n, axis)
    outward_cost = 2 * source_factor * g2 * (1 + along) ** 2
    inward_cost = 2 * source_factor * g2 * (1 - along) ** 2
    ruler = source_factor * (1 + 2 * g2 * along**2)

    # Match the physically measured initial distance before sending the pulse.
    def held_clock(path_integral):
        baseline_shift = -ruler * path_integral
        elapsed = 2 * baseline_shift + (outward_cost + inward_cost) * path_integral
        return elapsed - 2 * length * gain * home_load

    held = (held_clock(path_low), held_clock(path_high))
    aa, ab = gain * mb / length**2, -gain * ma / length**2
    mirror = ab * length**2 / 2
    receiver = aa * (2 * length) ** 2 / 2
    change = 2 * mirror - receiver
    return dict(
        empty_clock=2 * length,
        held=held,
        clock=tuple(t + change for t in held),
        release_minus_held=change,
        impulses=(ma * aa * 2 * length, mb * ab * 2 * length),
    )
