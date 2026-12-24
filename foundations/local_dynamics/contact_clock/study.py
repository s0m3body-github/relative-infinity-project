"""The finite four-port preparation, a resolved light path, and a circular-orbit control."""

import json
from fractions import Fraction as Q
from math import prod

from foundations.local_dynamics.free_clock.blocking.interval import PI, point, SCALE, I
from .law import root, rate, light_time, derivatives
from .shell_body import relaxed_rod
from gravity.static_fields.finite_gravity import rational


def endpoints(bounds, places=12):
    return I(point(bounds[0]).lo, point(bounds[1]).hi).strings(places)


def patch(edges):
    d = list(map(rational, edges))
    if len(d) != 3:
        raise ValueError("Specify the three opposite squared rod pairs")
    axes = [(sum(d) - 2 * e) / 8 for e in d]
    if min(axes) <= 0:
        raise ValueError("The four-port tetrahedron needs three positive axis lengths")
    face2 = (sum(d) ** 2 - 2 * sum(e * e for e in d)) / 16
    # Four congruent tubes. Their sections are the face areas, their lengths the inradius.
    conductance = point(face2) / (2 * PI * point(prod(axes)).sqrt())
    strength = point(Q(1, 25)) / conductance
    empty = point(Q(33, 4)).sqrt()
    clocks = {}
    for rule in ("transfer", "two checks"):
        low = root(Q(strength.lo, SCALE), rule)[0]
        high = root(Q(strength.hi, SCALE), rule)[1]
        fraction = I(point(rate(high, rule)).lo, point(rate(low, rule)).hi)
        clocks[rule] = (empty * fraction).strings(12)
    return dict(
        opposite_squared_rods=list(edges),
        conductance=conductance.strings(12),
        strength=strength.strings(12),
        empty_clock=empty.strings(12),
        clocks=clocks,
    )


def inverse_power(u, rule, n):
    f, fp, fpp = derivatives(u, rule)
    return (
        f**-n,
        -n * fp / f ** (n + 1),
        n * (n + 1) * fp**2 / f ** (n + 2) - n * fpp / f ** (n + 1),
    )


def circular(t, boundary_offset, rule):
    """Small radial oscillation about a circular orbit. t=q/r, offset=q/B."""
    t, boundary_offset = map(rational, (t, boundary_offset))
    if not 0 <= boundary_offset < t:
        raise ValueError("Place the orbit inside the outer boundary")
    u = t - boundary_offset
    a, ap, app = inverse_power(u, rule, 4)
    b, bp, bpp = inverse_power(u, rule, 2)
    denominator = 2 * a - t * ap
    if denominator == 0:
        raise ValueError("The circular orbit has no finite massive energy")
    e2 = (2 * b - t * bp) / denominator
    angular = (e2 * a - b) / t**2
    if angular <= 0 or e2 <= 0:
        raise ValueError("No massive circular orbit")
    k2 = 1 - (e2 * app - bpp) / (2 * angular)
    if k2 <= 0:
        raise ValueError("Unstable circular orbit")
    return (1 / point(k2).sqrt() - 1).strings(12)


def run():
    return dict(
        patches=[patch(e) for e in [(8, 8, 8), (6, 8, 10)]],
        optical_tube={n: endpoints(light_time(0, 1, 1, n)) for n in (1, 2, 64, 256)},
        circular_advance_in_turns={
            r: circular("0.1", "0.01", r) for r in ("transfer", "two checks")
        },
        relaxed_material_rod={
            rule: {
                key: endpoints(bounds)
                for key, bounds in relaxed_rod("0.04", rule).items()
            }
            for rule in ("transfer", "two checks")
        },
        terminal_strength=8,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
