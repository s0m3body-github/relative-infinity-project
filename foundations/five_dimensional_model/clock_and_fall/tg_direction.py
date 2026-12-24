"""A material clock's scalar and directional response to a ring of matter."""

import math
from fractions import Fraction

from .ring import phase, records
from .ring.timing.trajectories import ANGLE


def ring_intervals(radius, station, terms=24):
    """Bounds for mean 1/d and its outward derivative inside a circular wire."""
    radius, station = Fraction(radius), Fraction(station)
    if not 0 <= station < radius or not isinstance(terms, int) or terms < 1:
        raise ValueError("Use an interior station and a positive series length")
    t = station / radius
    load = Fraction(1)
    pull = Fraction(0)
    coefficient = Fraction(1)
    for n in range(1, terms + 1):
        coefficient *= Fraction(2 * n - 1, 2 * n) ** 2
        if n < terms:
            load += coefficient * t ** (2 * n)
            pull += 2 * n * coefficient * t ** (2 * n - 1)
    gap = 1 - t * t
    load_tail = coefficient * t ** (2 * terms) / gap
    pull_tail = 2 * coefficient * t ** (2 * terms - 1) * (terms / gap + t * t / gap**2)
    return (
        (load / radius, (load + load_tail) / radius),
        (pull / radius**2, (pull + pull_tail) / radius**2),
    )


def sector_moments(offset, panels, angular_panels=None, numeric=math):
    """Average 1/d and P2(s/d)/d through the actual uniform tungsten sector.

    The height integral is analytic. Pass numpy as numeric to evaluate a whole
    trajectory. At zero horizontal offset every azimuth gives the same integrand.
    """
    if abs(offset) >= phase.INNER:
        raise ValueError("The sampling line must lie inside the inner radius")
    angles = (
        [(0.0, 2 * ANGLE)] if offset == 0 else phase.gauss4(-ANGLE, ANGLE, angular_panels or panels)
    )
    volume = ANGLE * (phase.OUTER**2 - phase.INNER**2) * phase.HEIGHT
    sources = []
    for r, wr in phase.gauss4(phase.INNER, phase.OUTER, panels):
        for angle, wa in angles:
            b = math.hypot(r * math.cos(angle) - offset, r * math.sin(angle))
            sources.append((1 / b, wr * r * wa / volume))
    asinh = math.asinh if numeric is math else numeric.arcsinh

    def moments(z):
        high, low = z + phase.HEIGHT / 2, z - phase.HEIGHT / 2
        scalar = angular = 0.0
        for inverse_b, weight in sources:
            hi, lo = high * inverse_b, low * inverse_b
            k = asinh(hi) - asinh(lo)
            endpoints = hi / numeric.sqrt(1 + hi * hi) - lo / numeric.sqrt(1 + lo * lo)
            scalar += weight * k
            angular += weight * (k - 1.5 * endpoints)
        return scalar, angular

    return moments


def axis_gradients(z, panels=2):
    """Derivatives of the directional response for a beam shifted toward the arc or up."""
    gx = gz = 0.0
    mean_cosine = math.sin(ANGLE) / ANGLE
    normalization = 2 / ((phase.OUTER**2 - phase.INNER**2) * phase.HEIGHT)
    for y, wy in phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, panels):
        s = z - y
        for r, wr in phase.gauss4(phase.INNER, phase.OUTER, panels):
            d2 = r * r + s * s
            weight = normalization * wy * wr * r / (2 * d2**2.5)
            gx += weight * mean_cosine * r * (9 * s * s - d2)
            gz += weight * s * (7 * d2 - 9 * s * s)
    return gx, gz


def quadratic_intervals(a, b, c):
    """Closed intervals satisfying a*x*x + b*x + c <= 0."""
    infinity = math.inf
    if a == 0:
        if b == 0:
            return [(-infinity, infinity)] if c <= 0 else []
        root = -c / b
        return [(-infinity, root)] if b > 0 else [(root, infinity)]
    discriminant = b * b - 4 * a * c
    if discriminant < 0:
        return [(-infinity, infinity)] if a < 0 else []
    if discriminant == 0:
        root = -b / (2 * a)
        return [(-infinity, infinity)] if a < 0 else [(root, root)]
    q = -0.5 * (b + math.copysign(math.sqrt(discriminant), b))
    left, right = sorted((q / a, c / q))
    return [(left, right)] if a > 0 else [(-infinity, left), (right, infinity)]


def intersection(left, right):
    return [(max(a, c), min(b, d)) for a, b in left for c, d in right if max(a, c) <= min(b, d)]


def allowed_gain(scalar, angular, observed, se, scalar_gradient, angular_gradient):
    """Original pointwise two-error criterion with its own propagated position sensitivity."""
    s = scalar - observed
    x, z = scalar_gradient
    u, v = angular_gradient
    p2 = (2 * records.POSITION_SE) ** 2
    return quadratic_intervals(
        angular * angular - p2 * (u * u + v * v),
        2 * (s * angular - p2 * (x * u + z * v)),
        s * s - 4 * se * se - p2 * (x * x + z * z),
    )


def geometry():
    rows = []
    for r in (0, Fraction(1, 10), Fraction(1, 2)):
        load, pull = ring_intervals(1, r)
        rows.append(
            dict(
                radius_over_wall=float(r),
                ring_load=[str(v) for v in load],
                ring_outward_pull=[str(v) for v in pull],
                spherical_shell_load=1,
                spherical_shell_pull=0,
            )
        )
    return dict(
        units="radii R, loads M/R, outward accelerations GM/R^2",
        interior=rows,
        centre_axis_moments=dict(wire_normal=-0.5, wire_in_plane=0.25, spherical_shell=0),
        interpretation="A physical probe samples each position in a separate preparation.",
    )
