"""A finite shell-work and light-transfer calculation. Units are 2GM/c² and 2GM/c³."""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor

from foundations.process_budget.horizon import load_fraction
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational

RELEASE = 10
DETECTOR = 100
TICKS = 4000
LAST_EMISSION = F(99, 2)
X0 = F(1, RELEASE)
ENERGY2 = 1 - X0
JOIN = F(2, 3)  # z at compactness 1/2 for this release


def enclosed_mass(initial_radius, surface):
    q, outer = map(rational, (initial_radius, surface))
    if q < 0 or outer <= 0:
        raise ValueError(
            "Require a nonnegative shell label and positive surface radius."
        )
    return min((q / outer) ** 3, F(1))


def work(mass, before, after, saturated=False):
    mass, before, after = map(rational, (mass, before, after))
    if mass < 0 or not 0 < after <= before:
        raise ValueError(
            "Require an inward step at positive radius and nonnegative mass."
        )
    return load_fraction(mass / after, saturated) - load_fraction(
        mass / before, saturated
    )


def response_slope(x, saturated):
    return 1 / (4 * x**2) if saturated and x > F(1, 2) else F(1)


def acceleration(mass, radius, saturated=False):
    mass, radius = map(rational, (mass, radius))
    if mass < 0 or radius <= 0:
        raise ValueError("Mass must be nonnegative and radius positive.")
    return -mass * response_slope(mass / radius, saturated) / (2 * radius**2)


def vacuum_mass_slope(x, saturated):
    x = rational(x)
    return load_fraction(x, saturated) - x * response_slope(x, saturated)


def front_sign(mass, release, radius, saturated=False):
    mass, release, radius = map(rational, (mass, release, radius))
    fall2 = work(mass, release, radius, saturated)
    ruler2 = 1 - load_fraction(mass / release, saturated)
    if ruler2 <= 0:
        raise ValueError("The initial shell must admit a clock at rest.")
    return int(ruler2 > fall2) - int(ruler2 < fall2)


def transported_ruler2(mass, release, radius, deform=False):
    """Keep the original dust work and optionally change only the radial ruler response."""
    mass, release, radius = map(rational, (mass, release, radius))
    fall2 = work(mass, release, radius)
    if not mass < release:
        raise ValueError("The initial shell must admit a clock at rest.")
    return fall2 + 1 - load_fraction(mass / radius, deform)


def escape_speed_floor(mass, emission_radius):
    """A positive lower bound through the unforced exterior of the deformed-ruler model."""
    mass, radius = map(rational, (mass, emission_radius))
    if mass < 0 or radius <= 0:
        raise ValueError("Mass must be nonnegative and radius positive.")
    x = mass / radius
    return (1 - load_fraction(x, True)) / (2 * (1 + x))


def stationary_transfer(first, second):
    """Infer A H and A from two rest-clock norms and two proper radial speeds squared."""
    clock1, speed1 = map(rational, first)
    clock2, speed2 = map(rational, second)
    if min(clock1, clock2) <= 0 or min(speed1, speed2) < 0 or speed1 == speed2:
        raise ValueError(
            "Two distinguishable releases with positive rest-clock norms are required."
        )
    product = (clock2 - clock1) / (speed2 - speed1)
    return product, clock1 - product * speed1


@dataclass(frozen=True)
class Pulse:
    radius: tuple[F, F]
    arrival: tuple[F, F] | None


def rounded(low, high, scale):
    return F(floor(low * scale), scale), F(ceil(high * scale), scale)


def _fourth_bound(a, b, saturated_segment, receiver):
    """Bounds |weight^(4)|/4! by majorizing the local Taylor coefficients."""
    if saturated_segment:
        coeff = [4, 0, 0, 0, 0]
    else:
        d = X0 + ENERGY2 * a * a
        linear, quadratic = 2 * ENERGY2 * b / d, ENERGY2 / d
        inv = [1 / d]
        for j in range(1, 5):
            inv.append(linear * inv[j - 1] + (quadratic * inv[j - 2] if j >= 2 else 0))
        coeff = [sum(inv[k] * inv[j - k] for k in range(j + 1)) for j in range(5)]
    if receiver:
        return sum(coeff[j] / (1 - b) ** (5 - j) for j in range(5))
    return coeff[4]


class PulseGrid:
    """Enclose both clocks on radial work cells for the specified 199-flash protocol."""

    def __init__(self, divisions, saturated=False):
        if not isinstance(divisions, int) or divisions < 12:
            raise ValueError("Supply at least twelve phase cells per unit interval.")
        self.divisions = divisions
        self.saturated = saturated
        self.scale = 10**12 * divisions**5
        self.energy = root_bounds(ENERGY2, self.scale)
        self.clock = root_bounds(1 - F(1, DETECTOR), self.scale)
        stop = divisions if saturated else 2 * divisions
        self.nodes = sorted({F(k, divisions) for k in range(stop + 1)} | {JOIN})
        self.source = [(F(0), F(0))]
        self.receiver = [(F(0), F(0))]
        self.bounds = {}
        for i, (a, b) in enumerate(zip(self.nodes, self.nodes[1:])):
            for received, values in ((False, self.source), (True, self.receiver)):
                if received and b >= 1:
                    break
                bound = _fourth_bound(a, b, saturated and a >= JOIN, received)
                self.bounds[i, received] = bound
                values.append(self._extend(i, b, received, bound))
        self.source_low = [low for low, _ in self.source]
        self.source_high = [high for _, high in self.source]
        assert all(b > a for a, b in zip(self.source_low, self.source_low[1:]))
        assert all(b > a for a, b in zip(self.source_high, self.source_high[1:]))
        assert X0 + ENERGY2 * JOIN**2 == F(1, 2)

    def _extend(self, i, b, received, bound):
        a = self.nodes[i]
        mid, h = (a + b) / 2, b - a
        left, center, right = (self.weight(z) for z in (a, mid, b))
        if received:
            left, center, right = left / (1 - a), center / (1 - mid), right / (1 - b)
        simpson = h * (left + 4 * center + right) / 6
        error = h**5 * bound / 120
        factor = self.clock if received else self.energy
        base = (self.receiver if received else self.source)[i]
        return rounded(
            base[0] + 2 * factor[0] * max(0, simpson - error),
            base[1] + 2 * factor[1] * (simpson + error),
            self.scale,
        )

    def _at(self, z, received):
        i = bisect_right(self.nodes, z) - 1
        if self.nodes[i] == z:
            return (self.receiver if received else self.source)[i]
        bound = self.bounds.get((i, received))
        if bound is None:  # last partially sampled receiver cell before the pole
            bound = _fourth_bound(
                self.nodes[i], z, self.saturated and self.nodes[i] >= JOIN, received
            )
        return self._extend(i, z, received, bound)

    @property
    def crossing_time(self):
        if self.saturated:
            return None
        return self._at(F(1), False)

    def _phase(self, t):
        lo = self.nodes[bisect_right(self.source_high, t) - 1]
        hi = self.nodes[bisect_left(self.source_low, t)]
        derivative_floor = 2 * self.energy[0] * self.weight(hi)
        tolerance = F(1, 10**5 * self.divisions**4)
        while hi - lo > tolerance:
            mid = (lo + hi) / 2
            left, right = self._at(mid, False)
            if t < left:
                hi = mid
            elif t > right:
                lo = mid
            else:
                return (
                    max(lo, mid - (right - t) / derivative_floor),
                    min(hi, mid + (t - left) / derivative_floor),
                )
        return lo, hi

    def weight(self, z):
        """Half of dT/d(infall speed) at the surface."""
        if self.saturated and z >= JOIN:
            return F(4)
        return self.radius(z) ** 2

    def radius(self, z):
        if self.saturated and z > JOIN:
            return 4 * ENERGY2 * (1 - z * z)
        return 1 / (X0 + ENERGY2 * z * z)

    def pulse(self, emission):
        t = rational(emission)
        if not 0 <= t <= LAST_EMISSION:
            raise ValueError(
                "Emission lies outside the specified surface-clock record."
            )
        if t == 0:
            return Pulse((F(RELEASE), F(RELEASE)), (F(0), F(0)))
        lo, hi = self._phase(t)
        radius = self.radius(hi), self.radius(lo)
        if not self.saturated and lo >= 1:
            return Pulse(radius, None)
        if hi >= 1:
            raise ArithmeticError(
                "Refine to distinguish this emission from the marginal event."
            )
        return Pulse(radius, (self._at(lo, True)[0], self._at(hi, True)[1]))
