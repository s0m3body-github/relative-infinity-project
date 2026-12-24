"""Advance both ends of a reflection-symmetric rotor in a spatially varying metric."""

from cmath import sqrt as complex_root
from functools import lru_cache
from math import hypot, sqrt

from .rotor import rotating_data


@lru_cache(maxsize=2)
def quadrature(order):
    """Normalized integrals on a unit line and the unit reference triangle (Duffy map)."""
    if order == 2:
        offset = 1 / (2 * sqrt(3))
        line = ((0.5 - offset, 0.5), (0.5 + offset, 0.5))
    elif order == 3:
        offset = sqrt(0.6) / 2
        line = ((0.5 - offset, 5 / 18), (0.5, 4 / 9), (0.5 + offset, 5 / 18))
    else:
        raise ValueError("Choose quadrature order 2 or 3")
    triangle = tuple(
        (s, (1 - s) * t, 2 * (1 - s) * ws * wt) for s, ws in line for t, wt in line
    )
    return line, triangle


def slab_action(lower, upper, dt, tension, strength, order):
    """Two endpoint proper times and both triangulations of the two timelike panels.

    The potential is even under spatial inversion. The second panel and endpoint give
    the same scalar action as the first, including under variations of the independent
    positive endpoint. Coordinate times of the material cuts are prescribed.
    """
    line, triangle = quadrature(order)

    def geometry(x, y):
        twice_u = strength * (2 * x * x - y * y)
        if not -1 < twice_u.real < 1:
            raise ValueError(
                "The supplied potential changes the local metric signature"
            )
        return -1 + twice_u, 1 + twice_u

    def timelike_root(radicand):
        if radicand.real <= 0:
            raise ValueError(
                "The endpoint or binding area has left its timelike branch"
            )
        return complex_root(radicand)

    x0, y0 = lower
    x1, y1 = upper
    dx, dy = x1 - x0, y1 - y0
    proper_time = 0
    for s, weight in line:
        gt, gs = geometry(x0 + s * dx, y0 + s * dy)
        proper_time += weight * timelike_root(
            -(gt * dt * dt + gs * (dx * dx + dy * dy))
        )
    vertices = ((0, 0, 0), (0, x0, y0), (dt, x1, y1), (dt, 0, 0))
    twice_area_sum = 0
    for i, j, k in ((0, 1, 2), (0, 2, 3), (0, 1, 3), (1, 2, 3)):
        origin = vertices[i]
        vt, vx, vy = (a - b for a, b in zip(vertices[j], origin, strict=True))
        wt, wx, wy = (a - b for a, b in zip(vertices[k], origin, strict=True))
        # Minus the determinant of the induced metric in terms of its three minors.
        time_area = (vt * wx - wt * vx) ** 2 + (vt * wy - wt * vy) ** 2
        spatial_area = (vx * wy - vy * wx) ** 2
        for s, q, weight in triangle:
            gt, gs = geometry(origin[1] + s * vx + q * wx, origin[2] + s * vy + q * wy)
            twice_area_sum += weight * timelike_root(
                -gt * gs * time_area - gs * gs * spatial_area
            )
    return -2 * (proper_time + tension * twice_area_sum / 4)


def evolve(strength, *, cosine=0.6, sine=0.8, order=2):
    """Return one implicit material step from the same two incoming flat cuts.

    The sole prescribed external input is the static metric. A complex-step
    derivative gives the discrete momenta without using the analytic stress formula.
    """
    if abs(cosine * cosine + sine * sine - 1) > 1.0e-12:
        raise ValueError("Specify a unit orientation")
    dt, cs, sn, tension, _, _ = map(float, rotating_data())
    ch, sh = 153 / 185, 104 / 185
    current = (cosine * ch + sine * sh, sine * ch - cosine * sh)
    previous = (cs * current[0] + sn * current[1], cs * current[1] - sn * current[0])
    nominal = (cosine * ch - sine * sh, sine * ch + cosine * sh)

    def momentum(lower, upper, upper_end):
        values = []
        increment = 1.0e-22
        for axis in (0, 1):
            lo, hi = list(lower), list(upper)
            target = hi if upper_end else lo
            target[axis] += 1j * increment
            value = slab_action(lo, hi, dt, tension, strength, order).imag / increment
            values.append(value if upper_end else -value)
        return values

    incoming = momentum(previous, current, True)

    def residual(q):
        p = momentum(current, q, False)
        return p[0] - incoming[0], p[1] - incoming[1]

    q = list(nominal)
    for _ in range(12):
        rx, ry = residual(q)
        if max(abs(rx), abs(ry)) < 2.0e-14:
            break
        # The two independent stationarity equations determine the next radius and angle.
        h = 1.0e-5
        a, c = (
            (p - m) / (2 * h)
            for p, m in zip(
                residual((q[0] + h, q[1])), residual((q[0] - h, q[1])), strict=True
            )
        )
        b, d = (
            (p - m) / (2 * h)
            for p, m in zip(
                residual((q[0], q[1] + h)), residual((q[0], q[1] - h)), strict=True
            )
        )
        det = a * d - b * c
        q[0] -= (d * rx - b * ry) / det
        q[1] -= (a * ry - c * rx) / det
    mismatch = max(map(abs, residual(q)))
    if mismatch > 1.0e-12:
        raise ArithmeticError("The material endpoint momenta failed to match")
    outgoing = momentum(current, q, True)
    angular_change = (
        q[0] * outgoing[1]
        - q[1] * outgoing[0]
        - (current[0] * incoming[1] - current[1] * incoming[0])
    )
    return {
        "field_strength": strength,
        "order": order,
        "outgoing_endpoint": q,
        "displacement": hypot(q[0] - nominal[0], q[1] - nominal[1]),
        "momentum_mismatch": mismatch,
        "torque": angular_change / dt,
    }
