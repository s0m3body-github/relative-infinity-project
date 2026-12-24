"""Finite shell sums in geometric units. The fixed length unit also sets the log origin."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


@lru_cache(maxsize=4096)
def log_bounds(x, width):
    out = log_interval(rational(x), rational(width))
    return out["low"], out["high"]


def layers_of(layers):
    data = [(rational(r), rational(m)) for r, m in layers]
    if not data or any(r <= 0 or m <= 0 for r, m in data):
        raise ValueError("Supply positive shell radii and masses")
    return sorted(data)


@dataclass(frozen=True)
class RadialBlock:
    inner: F  # Support metadata, used when composing or checking disjoint bodies
    outer: F
    mass: F
    centre: F  # Sum of geometric shell mass divided by shell radius
    log_radius: tuple[F, F]  # Enclosure of the mass-weighted log radius
    binding: F  # Positive magnitude of Newtonian self-binding in geometric mass units


def join(inner, outer):
    if inner.outer > outer.inner:
        raise ValueError("The two radial blocks must be nested in increasing radius")
    return RadialBlock(
        inner.inner,
        outer.outer,
        inner.mass + outer.mass,
        inner.centre + outer.centre,
        tuple(x + y for x, y in zip(inner.log_radius, outer.log_radius, strict=True)),
        inner.binding + outer.binding + inner.mass * outer.centre,
    )


def summarize(layers, width):
    data = layers_of(layers)
    tol = rational(width) / sum(m for _, m in data)
    block = None
    for radius, mass in data:
        entry = RadialBlock(
            radius,
            radius,
            mass,
            mass / radius,
            tuple(mass * v for v in log_bounds(radius, tol)),
            mass**2 / (2 * radius),
        )
        block = entry if block is None else join(block, entry)
    return block


def enclosed_mass(layers, at):
    """Interior acceleration probe away from a surface with mass."""
    data, at = layers_of(layers), rational(at)
    if at <= 0 or any(r == at for r, m in data):
        raise ValueError("The probe must have positive radius off a shell")
    return sum((m for r, m in data if r < at), F(0))


def radial_grid(radius, level):
    """One finite core and geometric outer bins, with rational endpoints."""
    radius = rational(radius)
    if radius <= 0 or not isinstance(level, int) or level < 1:
        raise ValueError(
            "A positive support radius and integer refinement level are required"
        )
    ratio = 1 + F(1, 2**level)
    grid = [F(0), radius / 2**level]
    while grid[-1] < radius:
        grid.append(min(radius, ratio * grid[-1]))
    return grid


def profile_bounds(edges, masses, cap, width):
    """Enclose all sub-bin profiles with M([0,r]) <= cap*r^3 and these measured bin masses."""
    edges, masses = list(map(rational, edges)), list(map(rational, masses))
    cap = rational(cap)
    if (
        len(edges) != len(masses) + 1
        or len(masses) == 0
        or edges[0] != 0
        or cap <= 0
        or any(left >= right for left, right in zip(edges, edges[1:]))
        or any(m < 0 for m in masses)
        or sum(masses) <= 0
    ):
        raise ValueError(
            "Require ordered bins from zero and nonnegative masses of positive total"
        )
    total = F(0)
    for r, m in zip(edges[1:], masses, strict=True):
        total += m
        if total > cap * r**3:
            raise ValueError(
                "The observed bin masses violate the supplied central mass bound"
            )
    outer = summarize(
        [(r, m) for r, m in zip(edges[1:], masses, strict=True) if m], width
    )
    core = edges[1]
    h_loss = cap * core**2 / 2
    j_loss = cap * core**3 / 3
    for left, right, m in zip(edges[1:-1], edges[2:], masses[1:], strict=True):
        h_loss += m * (1 / left - 1 / right)
        j_loss += m * (right - left) / left  # log(right/left) <= (right-left)/left
    return {
        "centre": (outer.centre, outer.centre + h_loss),
        "log_radius": (outer.log_radius[0] - j_loss, outer.log_radius[1]),
        "binding": (outer.binding, outer.binding + total * h_loss),
    }


def junction_mass(layers, scale):
    """GR exterior mass at an instant of rest for nested dust shells on the ordinary branch."""
    if not isinstance(scale, int) or scale < 1:
        raise ValueError("A positive integer square-root precision is required")
    lo = hi = F(0)
    for r, rest in layers_of(layers):
        if 1 - 2 * hi / r <= (rest / r) ** 2:
            raise ValueError("The ordinary untrapped shell branch is not certified")
        low_root = root_bounds(1 - 2 * lo / r, scale)[0]
        high_root = root_bounds(1 - 2 * hi / r, scale)[1]
        self_term = rest**2 / (2 * r)
        lo, hi = lo + rest * low_root - self_term, hi + rest * high_root - self_term
    return lo, hi


def two_shells(layers, width):
    """Positive two-shell replacement with exact mass and central potential, log error <= width."""
    width = rational(width)
    if width <= 0:
        raise ValueError("Specify a positive absolute log-moment tolerance")
    source = summarize(layers, width / 16)
    mass, mean = source.mass, source.centre / source.mass
    start, stop = 1 / source.outer, 1 / source.inner
    if start == stop:
        return [(source.inner, mass)]

    def candidate(z):
        weight = mass * (mean - start) / (z - start)
        outer_mass = mass - weight
        return [(1 / z, weight)] + ([(source.outer, outer_mass)] if outer_mass else [])

    lo, hi = mean, stop
    # The derivative of the mass-weighted log moment is <= M*(mean-start)/(2*start^2).
    lipschitz = mass * (mean - start) / (2 * start**2)
    while lipschitz * (hi - lo) > width / 2:
        mid = (lo + hi) / 2
        trial = candidate(mid)
        below, above = summarize(trial, width / 16).log_radius
        if above < source.log_radius[0]:
            lo = mid
        elif below > source.log_radius[1]:
            hi = mid
        else:
            return trial
    return candidate((lo + hi) / 2)
