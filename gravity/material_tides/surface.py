"""Finite angular work and observable bounds for a linear, incompressible fluid interface."""

from fractions import Fraction as F
from math import comb

from gravity.static_fields.finite_gravity import rational


def local_stiffness(degree):
    if not isinstance(degree, int) or degree < 1:
        raise ValueError("A positive integral angular degree is required")
    return (degree - 1) * (degree + 2)


def ring_stiffness(degree, separation):
    """Translation-calibrated squared-difference work at eta=1-cos(theta)."""
    local_stiffness(degree)
    eta = rational(separation)
    if not 0 < eta <= 2:
        raise ValueError("A finite ring needs a separation in (0,2]")
    u = 1 - eta
    prior, current = F(1), u
    for l in range(2, degree + 1):
        prior, current = current, ((2 * l - 1) * u * current - (l - 1) * prior) / l
    return 2 * ((1 - current) / eta - 1)


def finite_stiffness(degree, rings, step):
    """Signed interpolation of finitely separated work readings at the reference surface."""
    step = rational(step)
    if not isinstance(rings, int) or rings < 1 or step <= 0 or rings * step > 2:
        raise ValueError("The chosen rings must have nonzero attainable separations")
    return sum(
        (-1) ** (j - 1) * comb(rings, j) * ring_stiffness(degree, j * step)
        for j in range(1, rings + 1)
    )


def two_node_polynomial(moments):
    """Return sum and product of Gaussian nodes reproducing a positive [0,1] contact measure."""
    z = list(map(rational, moments))
    if len(z) != 4 or z[0] <= 0:
        raise ValueError("Supply the zeroth through third moments of a nonzero measure")
    a, b, c, d = z
    # Positivity of the two localized degree-one Gram matrices is sufficient through degree three.
    if min(b, d, a - b, c - d, b * d - c * c, (a - b) * (c - d) - (b - c) ** 2) < 0:
        raise ValueError("Moments are incompatible with nonnegative contacts on [0,1]")
    gram = a * c - b * b
    if gram == 0:
        x = b / a
        return 2 * x, x * x
    return (a * d - b * c) / gram, (b * d - c * c) / gram


def oscillator_step(position, velocity, frequency_squared, dt, acceleration=0):
    """Implicit midpoint for a free shape mode with constant drive over one interval."""
    x, v, k, h, a = map(
        rational, (position, velocity, frequency_squared, dt, acceleration)
    )
    if k < 0:
        raise ValueError("A stable mode needs nonnegative squared frequency")
    midpoint_velocity = (v + h * (a - k * x) / 2) / (1 + k * h * h / 4)
    return x + h * midpoint_velocity, 2 * midpoint_velocity - v


def phase_error(max_frequency, time, steps):
    w, t = map(rational, (max_frequency, time))
    if min(w, t) < 0 or not isinstance(steps, int) or steps < 1:
        raise ValueError(
            "Supply a frequency bound, nonnegative duration and positive step count"
        )
    return (w * t) ** 3 / (12 * steps**2)


def exterior_order(radius_ratio, relative_tolerance):
    """Multipole order and bound in units G times total variation of moved mass / observer radius."""
    x, tol = map(rational, (radius_ratio, relative_tolerance))
    if not (0 <= x < 1 and tol > 0):
        raise ValueError("Require exterior observation and positive tolerance")
    order = 0
    tail = x / (1 - x)
    while tail > tol:
        order += 1
        tail *= x
    return order, tail
