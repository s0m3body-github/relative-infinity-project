"""Coefficients of the common weak gravitational field at fixed proper release separation."""

from fractions import Fraction as F

from gravity.budget_exchange.records import echo_leg_solution, shell_path
from gravity.static_fields.finite_gravity import rational
from .radial import layers_of, log_bounds


def recoil(length, a, b):
    """Two signed initial accelerations divided by c², along the A-to-B axis."""
    length, a, b = map(rational, (length, a, b))
    if length <= 0 or min(a, b) < 0:
        raise ValueError(
            "A positive separation and nonnegative geometric masses are required"
        )
    return b / length**2, -a / length**2


def echo(length, emitter, mirror, width):
    """Return an enclosure of c*tau - 2*length at first order in the masses."""
    length, width = rational(length), rational(width)
    if length <= emitter.outer + mirror.outer:
        raise ValueError("The two spherical supports must be disjoint")
    a, b = emitter.mass, mirror.mass
    clock = a - 2 * b - 2 * length * emitter.centre
    lo, hi = log_bounds(length, width / (2 * (a + b)))
    j0, j1 = (x + y for x, y in zip(emitter.log_radius, mirror.log_radius, strict=True))
    return clock + 2 * (a + b) * lo - 2 * j1, clock + 2 * (a + b) * hi - 2 * j0


def resolved_echo(length, layers_a, layers_b, spatial_response, cuts, width):
    """Independent leg-by-leg reference using every shell on each radial path segment."""
    length, spatial_response, width = map(rational, (length, spatial_response, width))
    a, b = layers_of(layers_a), layers_of(layers_b)
    cuts = list(map(rational, cuts))
    if (
        length <= a[-1][0] + b[-1][0]
        or not cuts
        or cuts[0] != 0
        or cuts[-1] != length
        or any(x >= y for x, y in zip(cuts, cuts[1:]))
    ):
        raise ValueError(
            "Require disjoint supports and ordered ray cuts from zero to the separation"
        )
    masses = [sum(m for _, m in group) for group in (a, b)]
    low = high = F(0)
    for group, ends in ((a, cuts), (b, [length - t for t in reversed(cuts)])):
        for r, m in group:
            const, ratio = shell_path(r, ends)
            left, right = log_bounds(ratio, width / (2 * sum(masses)))
            low += m * (const + left)
            high += m * (const + right)
    central = sum(m / r for r, m in a) + masses[1] / length
    return tuple(
        echo_leg_solution(length, *masses, spatial_response, integral, central, True)
        for integral in (low, high)
    )


def curvature_echo(length, half_spacing, relative_acceleration_over_c2, width):
    """Three separate releases at L-h,L,L+h. The relative acceleration at L fixes the scale."""
    length, h, relative, width = map(
        rational, (length, half_spacing, relative_acceleration_over_c2, width)
    )
    if not 0 < h < length or relative >= 0:
        raise ValueError(
            "Require three positive separations and attractive initial relative acceleration"
        )
    mass = -relative * length**2
    return tuple(
        2 * mass * x for x in log_bounds(1 - (h / length) ** 2, width / (2 * mass))
    )


def pack(a, b, max_length, epsilon):
    """Encode the pair's three independent profile coordinates, with masses supplied separately."""
    max_length, epsilon = map(rational, (max_length, epsilon))
    if epsilon <= 0 or max_length <= a.outer + b.outer:
        raise ValueError(
            "The protocol needs a positive tolerance and a nonoverlapping separation"
        )
    jlo, jhi = (x + y for x, y in zip(a.log_radius, b.log_radius, strict=True))
    if jhi - jlo > epsilon / 4:
        raise ValueError(
            "Refine the source log sums for the requested readout precision"
        )
    h_step, j_step = epsilon / (4 * max_length), epsilon / 4
    return (
        round(a.centre / h_step),
        round(b.centre / h_step),
        round((jlo + jhi) / (2 * j_step)),
    )


def packed_echo(words, masses, length, max_length, epsilon, reverse=False):
    """Certified echo for supplied masses and disjoint bodies over the agreed baseline range."""
    a, b = map(rational, masses)
    length, max_length, epsilon = map(rational, (length, max_length, epsilon))
    if (
        not 0 < length <= max_length
        or epsilon <= 0
        or min(a, b) <= 0
        or len(words) != 3
        or any(not isinstance(x, int) for x in words)
    ):
        raise ValueError("Invalid masses, baseline range, tolerance or integer record")
    h_a, h_b, j = words
    if reverse:
        a, b, h_a = b, a, h_b
    low, high = log_bounds(length, epsilon / (4 * (a + b)))
    centre = (
        (a + b) * (low + high)
        + a
        - 2 * b
        - 2 * length * h_a * epsilon / (4 * max_length)
        - 2 * j * epsilon / 4
    )
    return centre - epsilon, centre + epsilon


def echo_weights(lengths):
    """Annihilate a constant path offset and a constant central clock potential."""
    left, middle, right = map(rational, lengths)
    if not 0 < left < middle < right:
        raise ValueError("Require three different positive ordered baselines")
    first = (right - middle) / (middle - left)
    return first, -1 - first, F(1)
