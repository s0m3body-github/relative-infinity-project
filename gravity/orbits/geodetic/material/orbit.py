"""Circular Schwarzschild benchmark read from material vertices and their momenta."""

from fractions import Fraction as F
from math import atan2, cos, degrees, hypot, pi, sin, sqrt

from gravity.field_equations.hajduch import pi_bounds
from gravity.orbits.finite_free_fall import atan_small
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational

from .rotor import PAIRS, charges, evaluate, max_jump, rotating_data, rotation_cut


def angle_bounds(compactness, steps, *, flat_reference=False, scale=10**26):
    """Enclose the signed angle in radians of the common-tangent Cayley discretization."""
    u = rational(compactness)
    if not 0 <= u < F(1, 3) or not isinstance(steps, int) or steps < 8:
        raise ValueError(
            "A timelike circular orbit and at least eight sectors are needed"
        )
    if flat_reference and not u:
        return F(0), F(0)
    k0, k1 = root_bounds(1 - 3 * u, scale)
    pl, pu = pi_bounds(scale)
    a0 = atan_small(k0 * pl / steps, scale)[0]
    a1 = atan_small(k1 * pu / steps, scale)[1]
    if flat_reference:
        pl = steps * atan_small(pl / steps, scale)[0]
        pu = steps * atan_small(pu / steps, scale)[1]
    return 2 * (pl - steps * a1), 2 * (pu - steps * a0)


def circuit(compactness, steps):
    """Rebuild the bound slab in each local static tetrad and read the rest-frame axis.

    Each material cut has one tangent-space connection across its width. The separate
    tidal calculation tests the leading correction when the geometry varies across it.
    """
    u = float(compactness)
    if not 0 <= u < 1 / 3 or not isinstance(steps, int) or steps < 8:
        raise ValueError(
            "A timelike circular orbit and at least eight sectors are needed"
        )
    a, b = sqrt(u), sqrt(1 - 2 * u)
    v = a / b
    g = 1 / sqrt(1 - v * v)
    h = 2 * pi / steps
    k2 = 1 - 3 * u

    def generator(x):
        t, r, p, _ = x
        return (-a * r, -a * t + b * p, -b * r, 0.0)

    def link(x):
        once = generator(x)
        twice = generator(once)
        return tuple(
            q + (h * a1 + 0.5 * h * h * a2) / (1 + 0.25 * k2 * h * h)
            for q, a1, a2 in zip(x, once, twice, strict=True)
        )

    def rest(x):
        t, r, p, z = x
        return (g * (t - v * p), r, g * (p - v * t), z)

    # Columns map the initial material clock, rod x, rod y, and its normal into
    # (static time, outward radius, orbital tangent, orbit normal); spin starts radial.
    basis = [
        (g, 0.0, g * v, 0.0),
        (g * v, 0.0, g, 0.0),
        (0.0, 0.0, 0.0, 1.0),
        (0.0, 1.0, 0.0, 0.0),
    ]
    dt, cs, sn, tension, _, _ = map(float, rotating_data())
    turn = atan2(sn, cs)
    saved = None
    previous_spin = None
    angle = 0.0
    mismatch = 0.0
    initial_norm = None
    norm_change = 0.0
    for i in range(steps + 1):
        wire = rotation_cut(0.0, cos(i * turn), sin(i * turn))
        next_wire = rotation_cut(dt, cos((i + 1) * turn), sin((i + 1) * turn))
        # Transform the independent material positions. Angular momentum is only a readout.
        lo, hi = (
            [
                tuple(sum(x[j] * basis[j][a] for j in range(4)) for a in range(4))
                for x in cut
            ]
            for cut in (wire, next_wire)
        )
        slab = evaluate(lo, hi, [1.0, 0.0, 1.0], tension)
        if saved is not None:
            mismatch = max(mismatch, max_jump(saved, slab.incoming))
        _, j = charges([rest(x) for x in lo], [rest(p) for p in slab.incoming])
        spin = (j[PAIRS.index((2, 3))], -j[PAIRS.index((1, 3))])
        norm = hypot(*spin)
        if initial_norm is None:
            initial_norm = norm
        norm_change = max(norm_change, abs(norm - initial_norm))
        if previous_spin is not None:
            x, y = previous_spin
            xx, yy = spin
            angle += atan2(x * yy - y * xx, x * xx + y * yy)
        previous_spin = spin
        saved = [link(p) for p in slab.outgoing]
        basis = [link(c) for c in basis]
    return {
        "sectors": steps,
        "material_angle_deg": degrees(2 * pi + angle),
        "continuum_angle_deg": 360 * (1 - sqrt(k2)),
        "constituent_charge_error": mismatch,
        "rest_spin_norm_drift": norm_change,
    }


def flight_bounds(steps, *, flat_reference=False):
    """Signed GP-B circular-monopole circuit with the parent's fixed-period J2 correction."""
    from ..transport import ANGLE, GM, J2, PERIOD, YEAR, C, R, cube_bounds

    scale = 10**30
    pl, pu = pi_bounds(scale)
    t = 60 * PERIOD
    rl = cube_bounds(GM * (t / (2 * pu)) ** 2, scale)[0]
    ru = cube_bounds(GM * (t / (2 * pl)) ** 2, scale)[1]
    lo = angle_bounds(
        GM / (ru * C * C), steps, flat_reference=flat_reference, scale=scale
    )[0]
    hi = angle_bounds(
        GM / (rl * C * C), steps, flat_reference=flat_reference, scale=scale
    )[1]
    corrections = (1 - J2 * (R / rl) ** 2 / 2, 1 - J2 * (R / ru) ** 2 / 2)
    endpoints = [
        -YEAR * ANGLE / t * ang * j / p
        for ang in (lo, hi)
        for j in corrections
        for p in (pl, pu)
    ]
    return min(endpoints), max(endpoints)
