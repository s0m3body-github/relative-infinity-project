"""Finite energy-to-mass ratio in linear gravity. Bounds use exact nonnegative rationals."""

from fractions import Fraction as Q
from typing import NamedTuple

from gravity.static_fields.finite_gravity import rational

from .source import A, cumulative, cumulative_moment


def absorption(label, epsilon):
    """SR absorption event for photons launched at the given central-clock time."""
    tau, eps = map(rational, (label, epsilon))
    if eps < 0:
        raise ValueError("Beam energy must be nonnegative")
    j = cumulative(tau)
    h = tau * j - cumulative_moment(tau, 1)
    x = A + eps * h
    return {
        "x": x,
        "lab_time": tau + x,
        "momentum_over_E": j,
        "velocity": eps * j / (1 + eps * j),
        "mass_squared_over_m2": 1 + 2 * eps * j,
    }


class Bounds(NamedTuple):
    """Upper bounds on value magnitude and its y, epsilon and mixed derivatives."""

    value: Q
    y: Q = Q(0)
    e: Q = Q(0)
    ye: Q = Q(0)

    def __add__(a, b):
        return Bounds(*(v + w for v, w in zip(a, b)))

    def __mul__(a, b):
        return Bounds(
            a.value * b.value,
            a.y * b.value + a.value * b.y,
            a.e * b.value + a.value * b.e,
            a.ye * b.value + a.y * b.e + a.e * b.y + a.value * b.ye,
        )

    def reciprocal(a, lower):
        lo = rational(lower)
        return Bounds(
            1 / lo, a.y / lo**2, a.e / lo**2, a.ye / lo**2 + 2 * a.y * a.e / lo**3
        )

    def root(a, upper, lower):
        """Bounds for sqrt(a) with known upper and strictly positive lower root."""
        lo = rational(lower)
        return Bounds(
            rational(upper),
            a.y / (2 * lo),
            a.e / (2 * lo),
            a.ye / (2 * lo) + a.y * a.e / (4 * lo**3),
        )


def error_budget(epsilon):
    eps = rational(epsilon)
    if not 0 <= eps <= Q(1, 1000):
        raise ValueError("Certificate covers E/(mc²) through 1/1000")
    # On the observer domain, retarded launch label has |tau_y|<=1, |tau_e|<=2,
    # |tau_ye|<=3. |f|<=10 and |f'|<=630. The proof gives the implicit estimates.
    j = Bounds(Q(1), Q(10), Q(20), Q(1290))
    h = Bounds(Q(1), Q(1), Q(2), Q(23))
    one = Bounds(Q(1))
    y = Bounds(Q(2), Q(1))
    a = Bounds(A)
    ep = Bounds(eps, 0, 1)
    x = a + ep * h
    radius = (y * y + x * x).root(3, 1)
    static = (y * y + a * a).root(3, 1)
    invload = (one + ep * j).reciprocal(1)
    denominator = radius + ep * j * invload * x
    invden = denominator.reciprocal(1)
    # Exact endpoint energy difference after algebraic cancellation of the rest mass.
    # Subtraction is bounded by addition of magnitudes.
    displacement = h * (x + a) * (radius + static).reciprocal(2)
    energy = (
        j * invden + (displacement + j * x * invload) * static.reciprocal(1) * invden
    )
    stress = ep * j * j * invload * invden
    # Each null leg adds I_eps=-f(tau)*tau_eps/(t-tau), t-tau >= 1.
    p_e = 2 * (20 + energy.e)
    u_e = 2 * (40 + energy.e + stress.e)
    u_ye = 2 * (2620 + energy.ye + stress.ye)
    return {
        "epsilon": eps,
        "density_potential_derivative": p_e,
        "active_potential_derivative": u_e,
        "active_gradient_derivative": u_ye,
        "clock_bound": eps * 2 * (p_e + u_e + u_ye),
    }
