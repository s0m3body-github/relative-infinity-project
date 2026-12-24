"""Finite spherical work in geometric mass lengths, on the ordinary outward branch."""

from fractions import Fraction as F

from gravity.static_fields.finite_gravity import rational
from gravity.static_fields.compare_static_gravity import root_bounds


def kinematics(radius, boost, speed_coupling):
    r, s, lam = map(rational, (radius, boost, speed_coupling))
    if r <= 0 or s < 1:
        raise ValueError(
            "Require positive areal radius and a flat kinetic factor of at least one"
        )
    return r, s, 1 + lam * (s * s - 1)


def source_mass(load, radius, boost=1, speed_coupling=0):
    r, s, k = kinematics(radius, boost, speed_coupling)
    q = rational(load)
    if q < 0 or s - k * q / r <= 0:
        raise ValueError(
            "Require a nonnegative proper load with positive marginal work"
        )
    return s * q - k * q * q / (2 * r)


def add_shell(interior, radius, boost, mass, scale, speed_coupling=0):
    r, s, k = kinematics(radius, boost, speed_coupling)
    m, mu = map(rational, (interior, mass))
    if (
        not isinstance(scale, int)
        or scale < 1
        or min(m, mu) < 0
        or s * s - 2 * k * m / r <= max(0, k * mu / r) ** 2
    ):
        raise ValueError(
            "The two positive marginal-work branches and a positive root scale are required"
        )
    lo, hi = root_bounds(s * s - 2 * k * m / r, scale)
    return tuple(m + mu * d - k * mu * mu / (2 * r) for d in (lo, hi))


def radial_metric(mass, radius, speed_coupling=0):
    m, r, lam = map(rational, (mass, radius, speed_coupling))
    if m < 0 or r <= 0 or 2 * m >= r or 2 * lam * m >= r:
        raise ValueError("Require a static Lorentzian exterior")
    lapse2 = 1 - 2 * m / r
    return lapse2, (1 - 2 * lam * m / r) / lapse2


def ppn(speed_coupling=0):
    gamma = 1 - rational(speed_coupling)
    # First isotropic radius shift R = rho + gamma*m gives beta = gamma for this exact lapse.
    return gamma, gamma


def packet_point(mass, row):
    q, v, g = map(rational, row)
    if q <= 0:
        raise ValueError("A shell load must be positive")
    s = (rational(mass) + v) / q
    if s < 1 or s <= g:
        raise ValueError(
            "The matched source mass must be attainable on each ordinary branch"
        )
    # x = s²-1. Removing s² from squared work preserves collinearity.
    return s * s - 1, g * g - 2 * s * g


def metric_defect(mass, rows):
    """Collinearity of three finite mass preparations in squared energy versus squared speed."""
    if len(rows) != 3:
        raise ValueError("Three different positive loads are needed")
    points = [packet_point(mass, row) for row in rows]
    (x, y), (a, b), (c, d) = points
    if len({x, a, c}) < 3:
        raise ValueError("The matched preparations must have distinct speeds")
    return (a - x) * (d - y) - (c - x) * (b - y)


def interpolate(nodes, values, at):
    """Interpolate the consistency defect at fixed measured binding values and work increments."""
    nodes = list(map(rational, nodes))
    at = rational(at)
    if len(nodes) != 4 or len(set(nodes)) != 4 or len(values) != 4:
        raise ValueError("Four distinct measured masses and four defects are required")
    result = F(0)
    for i, (m, v) in enumerate(zip(nodes, values, strict=True)):
        term = rational(v)
        for j, x in enumerate(nodes):
            if i != j:
                term *= (at - x) / (m - x)
        result += term
    return result


def local_work(old_load, new_load, radius):
    q, p, r = map(rational, (old_load, new_load, radius))
    if r <= 0 or min(q, p) < 0 or max(q, p) >= r:
        raise ValueError("Require two ordinary static loads at a positive radius")
    return (q - p) * (1 - (q + p) / (2 * r))


def boundary_loss(old_mass, new_mass, radius, scale):
    """Proper boundary energy emitted, in mass lengths, for a positive exterior mass decrement."""
    a, b, r = map(rational, (old_mass, new_mass, radius))
    if not isinstance(scale, int) or scale < 1 or not 0 <= b <= a < r / 2:
        raise ValueError("Require a positive radius outside both source states")
    if a == b:
        return F(0), F(0)
    # Rationalize the difference of the quasilocal energies to avoid subtracting close roots.
    while True:
        da, db = [root_bounds(1 - 2 * m / r, scale) for m in (a, b)]
        if da[0] + db[0] > 0:
            return 2 * (a - b) / (da[1] + db[1]), 2 * (a - b) / (da[0] + db[0])
        scale *= 2


def layers_at_rest(radii, masses, scale):
    """Exterior mass and its sensitivity to every rest mass at fixed areal radii."""
    if not isinstance(scale, int) or scale < 1:
        raise ValueError("Require a positive integer enclosure scale")
    rs, mus = [list(map(rational, v)) for v in (radii, masses)]
    if (
        len(rs) != len(mus)
        or not rs
        or any(r <= 0 for r in rs)
        or any(b < a for a, b in zip(rs, rs[1:]))
        or any(mu < 0 for mu in mus)
    ):
        raise ValueError("Supply ordered radii and nonnegative rest masses")
    mlo = mhi = F(0)
    gains = []
    for r, mu in zip(rs, mus, strict=True):
        if 1 - 2 * mhi / r <= (mu / r) ** 2:
            raise ValueError("Exterior branch is not certified")
        local_scale = scale
        while True:
            dmin = root_bounds(1 - 2 * mhi / r, local_scale)[0]
            dmax = root_bounds(1 - 2 * mlo / r, local_scale)[1]
            if dmin > mu / r:
                break
            local_scale *= 2
        gain = (1 - mu / (r * dmin), 1 - mu / (r * dmax))
        new = (dmin - mu / r, dmax - mu / r)
        gains.append((gain, new))
        # The map in the enclosed mass has positive derivative under the branch check.
        mlo = add_shell(mlo, r, 1, mu, local_scale)[0]
        mhi = add_shell(mhi, r, 1, mu, local_scale)[1]
    path = (F(1), F(1))
    slopes = []
    for gain, new in reversed(gains):
        slopes.append((new[0] * path[0], new[1] * path[1]))
        path = (path[0] * gain[0], path[1] * gain[1])
    return mlo, mhi, list(reversed(slopes))


def gain_prediction(rows, masses, defect_bounds):
    """Predict the third finite work from the first two, with a bound from the cubic coefficient."""
    from math import prod

    nodes = list(map(rational, masses))
    if (
        len(rows) != 3
        or len(nodes) != 4
        or len(set(nodes)) != 4
        or len(defect_bounds) != 4
    ):
        raise ValueError(
            "Supply three loads and four distinct exterior masses with defect bounds"
        )
    q = [rational(row[0]) for row in rows]
    if min(q) <= 0 or len(set(q)) != 3:
        raise ValueError("Three distinct positive loads are needed")
    limits = list(map(rational, defect_bounds))
    if min(limits) < 0:
        raise ValueError("Absolute defect bounds must be nonnegative")
    x = [1 / qi**2 for qi in q]
    y0, y1 = [rational(rows[i][2]) / q[i] for i in (0, 1)]
    prediction = q[2] * (y0 + (y1 - y0) * (x[2] - x[0]) / (x[1] - x[0]))
    leading_bound = sum(
        d / abs(prod(m - n for n in nodes if n != m)) for m, d in zip(nodes, limits)
    )
    return prediction, q[2] * leading_bound / (2 * abs(x[1] - x[0]))


def grid_certificate(step, binding, masses):
    """Exact finite compatibility for the two packet widths and a shell table anchored at zero."""
    h = rational(step)
    v = list(map(rational, binding))
    nodes = list(map(rational, masses))
    if h <= 0 or len(v) < 7 or v[0] != 0 or len(nodes) != 4 or len(set(nodes)) != 4:
        raise ValueError(
            "Supply at least seven equally spaced loads starting at zero and four distinct masses"
        )
    triples = []
    work = []
    geometries = []
    for width in (1, 2):
        data = [
            (j * h, v[j], (v[j + width] - v[j - width]) / (2 * width * h))
            for j in range(width, len(v) - width)
        ]
        for m in nodes:
            (x0, y0), (x1, y1) = [packet_point(m, row) for row in data[:2]]
            if x0 == x1:
                raise ValueError(
                    "The two anchor preparations must have distinct speeds"
                )
            slope = (y1 - y0) / (x1 - x0)
            geometries.append(
                dict(width=width * h, mass=m, A=1 + y0 - slope * x0, C=1 + slope)
            )
        if width == 1:
            work = [row[2] for row in data]
        for third in data[2:]:
            three = (*data[:2], third)
            triples.append(
                dict(
                    width=width * h,
                    loads=[row[0] for row in three],
                    defects=[metric_defect(m, three) for m in nodes],
                )
            )
    compatible = all(not any(t["defects"]) for t in triples) and all(
        t["A"] > 0 and t["C"] > 0 for t in geometries
    )
    curvature = work[0] / h if compatible else None
    return dict(
        compatible=compatible,
        curvature=curvature,
        work_by_load=work,
        triples=triples,
        metrics=geometries,
        staggered_ambiguity=compatible and curvature == 0 and v[1] != 0,
    )


def dust_motion(interior, exterior, load, radius):
    """Squared proper areal speed and proper radial acceleration of an isolated cold shell."""
    m, p, mu, r = map(rational, (interior, exterior, load, radius))
    if m < 0 or p <= m or mu <= 0 or r <= 0:
        raise ValueError(
            "Positive rest load, radius and exterior mass increment are required"
        )
    e = (p - m) / mu + mu / (2 * r)
    speed2 = e**2 - 1 + 2 * m / r
    if speed2 < 0 or e <= mu / r:
        raise ValueError(
            "The chosen radius is inaccessible on the positive outgoing-normal branch"
        )
    return speed2, -(p + m) / (2 * r * r) - mu**2 / (4 * r**3)


def relative_clock_squared(mass, emitter_radius, receiver_radius):
    """Squared ratio of two stationary proper clocks using a finite receiver as time standard."""
    return (
        radial_metric(mass, emitter_radius)[0] / radial_metric(mass, receiver_radius)[0]
    )


def surface_load(load, old_radius, new_radius, work_per_r2):
    """Finite first law of an adiabatic shell at constant 4π times tangential surface pressure."""
    q, r, t, w = map(rational, (load, old_radius, new_radius, work_per_r2))
    result = q - w * (t * t - r * r)
    if min(q, r, t, result) <= 0:
        raise ValueError("Both endpoints need positive radii and proper loads")
    return result


def surface_acceleration(load, radius, boost, work_per_r2):
    """Proper areal acceleration with a supplied surface work response, for an empty interior."""
    q, r, s, w = map(rational, (load, radius, boost, work_per_r2))
    if q <= 0 or r <= 0 or s < 1 or s <= q / r:
        raise ValueError(
            "Require positive rest load, radius and ordinary outward normal"
        )
    return -s * q / (2 * r * r) + 2 * w * r * s * (s - q / r) / q
