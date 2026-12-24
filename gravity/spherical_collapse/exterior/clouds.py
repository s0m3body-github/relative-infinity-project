"""Two independently assembled dust clouds and their regular Lagrangian histories."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache

from gravity.field_equations.hajduch import pi_bounds
from gravity.orbits.finite_free_fall import atan_bounds
from gravity.spherical_collapse.collapse import work
from gravity.static_fields.finite_gravity import rational

from .interval import I

MIRROR = F(3, 2)
STATION = F(8, 5)
MARKER = F(13, 5)
SCALE = 10**23
PI = pi_bounds(SCALE * 100)


@dataclass(frozen=True)
class Cloud:
    name: str
    surface: F
    concentration: F

    def mass(self, q):
        y = rational(q) / self.surface
        if y < 0:
            raise ValueError("Shell labels are nonnegative.")
        if y >= 1:
            return F(1)
        return y**3 * (1 + self.concentration * (1 - y * y))

    def cells(self, count):
        if not isinstance(count, int) or count < 1:
            raise ValueError("Use a positive number of material shells.")
        previous = F(0)
        for i in range(1, count + 1):
            q = self.surface * i / count
            mass = self.mass(q)
            yield q, mass - previous
            previous = mass


CLOUDS = (Cloud("uniform", F(5, 2), F(0)), Cloud("concentrated", F(49, 20), F(1, 32)))
MATCHED_SURFACE = (Cloud("uniform", CLOUDS[1].surface, F(0)), CLOUDS[1])


def _linear_time(mass, q, r):
    scale = I(q**3 / mass).sqrt()
    if r == 0:
        return scale * I(*PI) / 2
    y = I(q / r - 1).sqrt()
    angle = I(atan_bounds(y.low, PI, SCALE)[0], atan_bounds(y.high, PI, SCALE)[1])
    return scale * (angle + y * (r / q))


@cache
def crossing_time(mass, q, radius, law):
    mass, q, r = map(rational, (mass, q, radius))
    if (
        law not in ("smooth", "saturated", "ruler")
        or not 0 <= r <= q
        or not 0 < 2 * mass <= q
    ):
        raise ValueError(
            "Require positive enclosed mass, weak release, and an inward crossing."
        )
    if r == q:
        return I(0)
    if law != "saturated" or r >= 2 * mass:
        return _linear_time(mass, q, r)
    start = _linear_time(mass, q, 2 * mass)
    speed = I(1 - r / (4 * mass) - mass / q).sqrt()
    join_speed = I(F(1, 2) - mass / q).sqrt()
    return start + 8 * mass * (speed - join_speed)


def radius_at(mass, q, time, law):
    mass, q, t = map(rational, (mass, q, time))
    if t < 0 or t >= crossing_time(mass, q, 0, law).low:
        raise ValueError("Require a regular pre-focusing time.")
    if t == 0:
        return I(q)
    low, high = F(0), q
    for _ in range(36):
        mid = (low + high) / 2
        clock = crossing_time(mass, q, mid, law)
        if t < clock.low:
            low = mid
        elif t > clock.high:
            high = mid
        else:
            # A second point separates any exact dyadic crossing from the time enclosure.
            left, right = (low + mid) / 2, (mid + high) / 2
            if (
                crossing_time(mass, q, left, law).low <= t
                or crossing_time(mass, q, right, law).high >= t
            ):
                raise ArithmeticError("Increase the precision of the crossing times.")
            low, high = left, right
    return I(low, high)


def earliest_focus():
    # Initial mean density is maximal at the center of the concentrated cloud.
    cloud = CLOUDS[1]
    return I(*PI) * I(cloud.surface**3 / (1 + cloud.concentration)).sqrt() / 2


def surface_density_ratio(cloud, radius):
    """Local interior dust density divided by 3m/(4πR³) at the moving boundary."""
    radius = rational(radius)
    time = crossing_time(1, cloud.surface, radius, "smooth")
    if cloud.concentration == 0:
        return I(1)
    speed = I(work(1, cloud.surface, radius)).sqrt()
    d = cloud.concentration
    return radius * (3 - 2 * d) / (3 * (radius + d * time * speed))


def shell_state(cloud, count, time, law):
    enclosed = F(0)
    for q, increment in cloud.cells(count):
        enclosed += increment
        r = radius_at(enclosed, q, time, law)
        saturated = law == "saturated"
        u2 = (
            I(0)
            if time == 0
            else I(
                work(enclosed, q, min(q, r.high), saturated),
                work(enclosed, q, r.low, saturated),
            )
        )
        yield q, increment, enclosed, r, -u2.sqrt()
