"""Independent clock integration for the two branches of a local two-rail exchange."""

from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cached_property, partial

from gravity.spherical_collapse.collapse import DETECTOR, LAST_EMISSION, RELEASE, TICKS
from gravity.spherical_collapse.exterior.interval import ONE, ZERO, I, Taylor
from gravity.static_fields.finite_gravity import rational

from .transport import ENERGY, X0

DETECTOR_RATE = I(1 - F(1, DETECTOR)).sqrt()


def densities(s, ordinary):
    x = X0 + s * s
    u = x.sqrt()
    # Writing constant intervals on the right permits both dyadic and Taylor inputs.
    p = X0 / (u * ENERGY + s)
    lorentz = u * p + ENERGY
    proper = 2 / (x * x)
    values = [proper, proper * lorentz, proper * s / (1 + u)]
    if ordinary:
        values.append(proper * s / (1 - u))
    return values


def _variable(a, b):
    return Taylor([I(a, b), ONE, ZERO, ZERO, ZERO])


def panel(a, b, values, majorants=None):
    if a == b:
        return [ZERO for _ in values(I(a))]
    if majorants is None:
        coeff = values(_variable(a, b))
        majorants = [max(abs(v.c[4].low), abs(v.c[4].high)) for v in coeff]
    h = b - a
    samples = zip(values(I(a)), values(I((a + b) / 2)), values(I(b)), strict=True)
    total = []
    for (left, mid, right), bound in zip(samples, majorants, strict=True):
        estimate = (left + 4 * mid + right) * h / 6
        err = h**5 * bound / 120
        total.append(estimate + I(-err, err))
    return total


@dataclass(frozen=True)
class Pulse:
    radius: I
    source_clock_rate: I
    ordinary: I | None
    fast: I


class ClockGrid:
    """Integrate proper time, network time and the two independently propagated rays."""

    def __init__(self, divisions):
        if not isinstance(divisions, int) or divisions < 16:
            raise ValueError("Use at least sixteen infall-speed cells per unit.")
        self.n = divisions
        self.sums = [[ZERO] * 4]
        self.bounds = []
        for i in range(2 * divisions):
            a, b = F(i, divisions), F(i + 1, divisions)
            ordinary = b < ENERGY.low
            coeff = densities(_variable(a, b), ordinary)
            bounds = [max(abs(v.c[4].low), abs(v.c[4].high)) for v in coeff]
            self.bounds.append(bounds)
            inc = panel(a, b, partial(densities, ordinary=ordinary), bounds)
            self.sums.append([v + w for v, w in zip(self.sums[-1], inc)])
        self.highs = [row[0].high for row in self.sums]

    def at(self, s, proper_only=False):
        i = int(s * self.n)
        a = F(i, self.n)
        base = self.sums[i]
        if a == s:
            return base[:1] if proper_only else base
        if proper_only:
            fn = lambda z: [2 / ((X0 + z * z) * (X0 + z * z))]
            return [base[0] + panel(a, s, fn, self.bounds[i][:1])[0]]
        ordinary = s < ENERGY.low
        bounds = self.bounds[i]
        inc = panel(
            a,
            s,
            partial(densities, ordinary=ordinary),
            bounds if len(bounds) == 3 + ordinary else None,
        )
        return [v + w for v, w in zip(base, inc)]

    def phase(self, t):
        i = bisect_left(self.highs, t)
        if i == 0:
            return ZERO
        lo, hi = F(i - 1, self.n), F(i, self.n)
        while self.at(hi, True)[0].low < t:
            hi += F(1, self.n)
        for _ in range(45):
            mid = (lo + hi) / 2
            value = self.at(mid, True)[0]
            if value.high < t:
                lo = mid
            elif value.low > t:
                hi = mid
            else:
                floor = 2 / (X0 + hi * hi) ** 2
                lo = max(lo, mid + (t - value.high) / floor)
                hi = min(hi, mid + (t - value.low) / floor)
                break
        return I(lo, hi)

    def crossing(self):
        return TICKS * I(
            self.at(ENERGY.low, True)[0].low, self.at(ENERGY.high, True)[0].high
        )

    @cached_property
    def first_fast(self):
        # Difference of flights from the release radius to the detector on one clock.
        def difference(r):
            u = 1 / r.sqrt()
            return [-2 * u / (1 - u * u)]

        h = F(DETECTOR - RELEASE, self.n)
        value = sum(
            (
                panel(RELEASE + i * h, RELEASE + (i + 1) * h, difference)[0]
                for i in range(self.n)
            ),
            ZERO,
        )
        return TICKS * DETECTOR_RATE * value

    def pulse(self, tick):
        t = rational(tick) / TICKS
        if not 0 <= t <= LAST_EMISSION:
            raise ValueError("Use the specified surface emission window.")
        s = self.phase(t)
        x = X0 + s * s
        lo, hi = self.at(s.low), self.at(s.high)

        def elapsed(index):
            return (
                TICKS
                * DETECTOR_RATE
                * I((lo[1] + lo[index]).low, (hi[1] + hi[index]).high)
            )

        if s.low <= ENERGY.high and s.high >= ENERGY.low:
            raise ArithmeticError(
                "Refine to separate the pulse from the marginal surface."
            )
        u = x.sqrt()
        rate = 1 / (ENERGY + u * X0 / (u * ENERGY + s))
        return Pulse(
            1 / x,
            rate,
            elapsed(3) if s.high < ENERGY.low else None,
            self.first_fast + elapsed(2),
        )


def converted_echo(cells):
    """Station's proper round trip with ordinary or period-two reflection at the mirror."""
    from gravity.spherical_collapse.exterior.clouds import MIRROR, STATION

    if not isinstance(cells, int) or cells < 1:
        raise ValueError("Use a positive number of exterior cells.")
    h = (STATION - MIRROR) / cells

    def legs(r):
        u = 1 / r.sqrt()
        return [1 / (1 + u), 1 / (1 - u)]

    inside, outside = ZERO, ZERO
    for j in range(cells):
        a, b = panel(MIRROR + j * h, MIRROR + (j + 1) * h, legs)
        inside += a
        outside += b
    ticks = TICKS * I(1 - 1 / STATION).sqrt()
    return ticks * (inside + outside), ticks * (2 * inside)
