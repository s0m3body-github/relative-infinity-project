"""A finite, static, one-clock record from the observable axial relative acceleration."""

from fractions import Fraction as F
from math import factorial

from gravity.static_fields.finite_gravity import rational


def segments(edges, values, jumps):
    edges, values, jumps = [tuple(map(rational, seq)) for seq in (edges, values, jumps)]
    if (
        len(edges) < 2
        or edges[0] != 0
        or len(values) + 1 != len(edges)
        or len(jumps) + 2 != len(edges)
        or any(a >= b for a, b in zip(edges, edges[1:]))
    ):
        raise ValueError(
            "Specify ordered positions from zero, a tide per bin and a gradient jump per inner boundary"
        )
    return edges, values, jumps


def tidal_echo(edges, tides, jumps):
    """Linear correction to round-trip light length. Tide is relative acceleration per distance / c²."""
    edges, tides, jumps = segments(edges, tides, jumps)
    length = edges[-1]
    result = F(0)
    for a, b, q in zip(edges[:-1], edges[1:], tides, strict=True):
        weight = length**2 * (b - a) + ((length - a) ** 3 - (length - b) ** 3) / 3
        result += q * weight
    for x, kick in zip(edges[1:-1], jumps, strict=True):
        result += kick * (length**2 + (length - x) ** 2)
    return result


def tidal_enclosure(edges, tides, jumps):
    """All sub-bin tides and surface gradient jumps between the given pointwise bounds."""
    tides, jumps = [
        [(rational(lo), rational(hi)) for lo, hi in seq] for seq in (tides, jumps)
    ]
    if any(lo > hi for lo, hi in tides + jumps):
        raise ValueError("A lower bound must not exceed its upper bound")
    return tuple(
        tidal_echo(edges, [p[i] for p in tides], [p[i] for p in jumps]) for i in (0, 1)
    )


def resolved_static_echo(
    edges, tides, jumps, initial_potential, initial_gradient, ruler_response
):
    """Independent polynomial potential, two coordinate flight legs and the emitting clock."""
    edges, tides, jumps = segments(edges, tides, jumps)
    u0, g0, k = map(rational, (initial_potential, initial_gradient, ruler_response))
    u, g, path = u0, g0, F(0)
    for i, (a, b, q) in enumerate(zip(edges[:-1], edges[1:], tides, strict=True)):
        h = b - a
        path += u * h + g * h * h / 2 + q * h**3 / 6
        u += g * h + q * h * h / 2
        g += q * h
        if i < len(jumps):
            g += jumps[i]
    l = edges[-1]
    shift_to_proper = -k * path
    reflection = g * l * l / 2
    reception = g0 * (2 * l) ** 2 / 2
    outward = shift_to_proper + reflection + (1 + k) * path
    inward = shift_to_proper + reflection - reception + (1 + k) * path
    return outward + inward - 2 * l * u0


def de_sitter_echo(length, tide, width):
    """Exact GR proper light length enclosed on 0 <= 4*tide*L² < 1 (central geodesic clock)."""
    length, q, width = map(rational, (length, tide, width))
    t = 4 * q * length**2
    if length <= 0 or width <= 0 or not 0 <= t < 1:
        raise ValueError("Require positive length and tolerance and 0 <= 4*tide*L² < 1")
    # Coefficients of sec(z). Their absolute values are at most one since
    # sum_{k>=1} 1/(2k)! <= (1/2)/(1-1/12) < 1 in the reciprocal recurrence.
    coef = [F(1)]
    total = 2 * length
    n = 0
    while True:
        remainder = 2 * length * t ** (n + 1) / ((2 * n + 3) * (1 - t))
        if 2 * remainder <= width:
            return total - remainder, total + remainder
        n += 1
        coef.append(
            -sum((-1) ** k * coef[n - k] / factorial(2 * k) for k in range(1, n + 1))
        )
        total += 2 * length * coef[-1] * t**n / (2 * n + 1)


def shell_tidal_echo(length, emitter, mirror, width):
    """Integrate the exterior tide 2m/s³ and the signed surface impulse of every shell."""
    from .radial import layers_of, log_bounds

    length, width = map(rational, (length, width))
    emitter, mirror = layers_of(emitter), layers_of(mirror)
    if length <= emitter[-1][0] + mirror[-1][0] or width <= 0:
        raise ValueError("Require separated shells and a positive interval width")
    mass = sum(m for _, m in emitter + mirror)
    lo = hi = F(0)
    # W in distance from each source is c0+c1*s+s². The hollow interior has zero axial tide.
    for shells, c0, c1 in (
        (emitter, 2 * length**2, -2 * length),
        (mirror, length**2, 0),
    ):
        for r, m in shells:
            regular = c0 * (1 / r**2 - 1 / length**2) / 2 + c1 * (1 / r - 1 / length)
            jump = -m * (c0 + c1 * r + r**2) / r**2
            a, b = log_bounds(length / r, width / (2 * mass))
            lo += 2 * m * (regular + a) + jump
            hi += 2 * m * (regular + b) + jump
    return lo, hi
