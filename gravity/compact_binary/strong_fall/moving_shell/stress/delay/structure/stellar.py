"""Spin inertia, affine quadrupole and static tide of a spherical polytrope."""

from dataclasses import dataclass
from functools import cache
from math import isfinite, sqrt


@dataclass(frozen=True)
class Response:
    inertia: float  # I / (M R²)
    frequency2: float  # omega² R³ / (G M)

    def __post_init__(self):
        if not all(isfinite(x) and x > 0 for x in (self.inertia, self.frequency2)):
            raise ValueError("Both stellar coefficients must be finite and positive")

    def time_scale(self):
        """Multiplier of the uniform-fluid Kelvin period for the same mass and radius."""
        return sqrt(0.8 / self.frequency2)

    def spin_radius(self, radius):
        """Radius giving the same I in the existing I = 0.2 M R² spin routine."""
        return radius * sqrt(self.inertia / 0.2)


LEGACY = Response(0.2, 0.8)
LEGACY_PAIR = (LEGACY, LEGACY)


@dataclass(frozen=True)
class Polytrope:
    surface: float  # first zero of the Lane–Emden function
    inertia: float
    binding: float  # |W| R / (G M²)
    apsidal: float  # fluid k2 (half the potential Love number)

    @property
    def frequency2(self):
        return 8 * self.binding / (15 * self.inertia)

    @property
    def response(self):
        return Response(self.inertia, self.frequency2)


@cache
def polytrope(index, steps_per_unit=256):
    """Integrate Lane–Emden, the binding and inertia integrals, and l=2 Radau."""
    if (
        not 0 <= index <= 3
        or not isinstance(steps_per_unit, int)
        or steps_per_unit < 32
    ):
        raise ValueError(
            "Use a polytropic index in [0,3] and at least 32 steps per unit"
        )
    h = 1 / steps_per_unit
    x = h
    state = (
        1 - x**2 / 6 + index * x**4 / 120,
        x**3 / 3 - index * x**5 / 30,
        x**5 / 5 - index * x**7 / 42,
        x**5 / 15 - 4 * index * x**7 / 315,
        2 * index * x**2 / 35,
    )

    def slope(x, state):
        theta, mass, _, _, eta = state
        rho = max(0.0, theta) ** index
        mass_prime = x**2 * rho
        density_ratio = x * mass_prime / (3 * mass)
        return (
            -mass / x**2,
            mass_prime,
            x**2 * mass_prime,
            mass * x * rho,
            (6 - eta * (eta - 1) - 6 * density_ratio * (1 + eta)) / x,
        )

    def advance(x, state, step):
        def shifted(rate, factor):
            return tuple(y + factor * v for y, v in zip(state, rate))

        a = slope(x, state)
        b = slope(x + step / 2, shifted(a, step / 2))
        c = slope(x + step / 2, shifted(b, step / 2))
        d = slope(x + step, shifted(c, step))
        return tuple(
            y + step * (w + 2 * u + 2 * v + z) / 6
            for y, w, u, v, z in zip(state, a, b, c, d)
        )

    while True:
        end = advance(x, state, h)
        if end[0] <= 0:
            break
        x, state = x + h, end
    lo, hi = 0, h
    for _ in range(45):
        mid = (lo + hi) / 2
        if advance(x, state, mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    step = (lo + hi) / 2
    _, mass, moment, work, eta = advance(x, state, step)
    surface = x + step
    return Polytrope(
        surface,
        2 * moment / (3 * mass * surface**2),
        work * surface / mass**2,
        (3 - eta) / (2 * (2 + eta)),
    )
