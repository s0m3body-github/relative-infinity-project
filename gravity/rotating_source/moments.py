"""Normalized Cartesian shape moments and exact angular selection for a rotating ring."""

from fractions import Fraction as F
from functools import lru_cache
from math import ceil, comb, factorial, floor

from gravity.orbits.finite_free_fall import atan_bounds
from gravity.static_fields.compare_static_gravity import root_bounds
from simulator.local import pi_interval


def scale(interval, factor):
    a, b = interval
    return (factor * a, factor * b) if factor >= 0 else (factor * b, factor * a)


def rounded(interval, denominator=10**33):
    a, b = interval
    return F(floor(a * denominator), denominator), F(ceil(b * denominator), denominator)


def ring_factor(count, harmonic):
    """Sum of equal angular phase factors, choosing zero phase on the first slug."""
    if count < 1:
        raise ValueError("A ring needs at least one mass")
    return count if harmonic % count == 0 else 0


@lru_cache(maxsize=None)
def circle_coefficient(a, b, harmonic):
    """Complex Fourier coefficient of cos(theta)^a sin(theta)^b at +harmonic."""
    if a + b < harmonic or (a + b - harmonic) % 2:
        return F(0), F(0)
    minus = (a + b - harmonic) // 2
    weight = F(
        sum(
            (-1) ** j * comb(a, minus - j) * comb(b, j)
            for j in range(max(0, minus - a), min(b, minus) + 1)
        ),
        2 ** (a + b),
    )
    re, im = ((1, 0), (0, -1), (-1, 0), (0, 1))[b % 4]
    return re * weight, im * weight


def disk_moment(a, b):
    """Mean of x^a y^b on a uniform unit disk."""
    if a % 2 or b % 2:
        return F(0)
    j, k = a // 2, b // 2
    return F(
        factorial(a) * factorial(b),
        4 ** (j + k) * factorial(j) * factorial(k) * factorial(j + k + 1),
    )


@lru_cache(maxsize=None)
def cap_angles(s):
    c = root_bounds(1 - s * s, 10**45)
    pi = rounded(pi_interval(164), 10**45)
    a_lo = atan_bounds(c[0] / s, pi, 10**45)[0]
    a_hi = atan_bounds(c[1] / s, pi, 10**45)[1]
    return rounded((pi[0] / 2 - a_hi, pi[1] / 2 - a_lo), 10**44), c


@lru_cache(maxsize=None)
def sine_integral(n, s):
    """Coefficients of t and cos(t) in the integral of sin(u)^(2n), sin(t)=s."""
    if n == 0:
        return F(1), F(0)
    a, b = sine_integral(n - 1, s)
    return (2 * n - 1) * a / (2 * n), ((2 * n - 1) * b - s ** (2 * n - 1)) / (2 * n)


def area_integral(j, k, s):
    t, c = cap_angles(s)
    a = b = F(0)
    for v in range(k + 2):
        x, y = sine_integral(j + v, s)
        weight = (-1) ** v * comb(k + 1, v)
        a += weight * x
        b += weight * y
    lo, hi = scale(t, a)
    left, right = scale(c, b)
    return lo + left, hi + right


@lru_cache(maxsize=None)
def clipped_disk(a, b, s):
    """Mean y^a z^b on the unit disk between the vertical flats y=±s."""
    if not 0 < s <= 1:
        raise ValueError("The half-width must lie within the circular face")
    if s == 1 or a % 2 or b % 2 or a + b == 0:
        value = disk_moment(a, b)
        return value, value
    norm_lo, norm_hi = area_integral(0, 0, s)
    lo, hi = area_integral(a // 2, b // 2, s)
    return rounded((max(F(0), lo) / ((b + 1) * norm_hi), hi / ((b + 1) * norm_lo)))


def clipped_box(a, b, left, right):
    if left == right or a + b == 0:
        return clipped_disk(a, b, left)
    if not 0 < left <= right <= 1:
        raise ValueError("Invalid range of flat-to-radius ratios")
    # Both unnormalized even-moment integrals and areas grow with strip width.
    area_lo = area_integral(0, 0, left)[0]
    area_hi = area_integral(0, 0, right)[1]
    low = area_integral(a // 2, b // 2, left)[0]
    high = area_integral(a // 2, b // 2, right)[1]
    return rounded((max(F(0), low) / ((b + 1) * area_hi), high / ((b + 1) * area_lo)))


class ShapeMoments:
    """Moments of the combined centred offsets of one slug and the mirror."""

    def __init__(self, survey, upper=None):
        self.s = survey
        self.upper = survey if upper is None else upper
        self.combined = lru_cache(maxsize=None)(self._combined)
        self.mirror = lru_cache(maxsize=None)(self._mirror)
        self.slug = lru_cache(maxsize=None)(self._slug)

    def _slug(self, i, j, k):
        weight = disk_moment(i, j) / (k + 1)
        return tuple(
            weight * s.slug_radius ** (i + j) * (s.slug_length / 2) ** k
            for s in (self.s, self.upper)
        )

    def _mirror(self, i, j, k):
        low, high = self.s, self.upper
        left = low.flat_width / (2 * high.mirror_radius) if high.mirror_radius else F(1)
        right = high.flat_width / (2 * low.mirror_radius) if low.mirror_radius else F(1)
        a, b = clipped_box(j, k, left, right)
        return tuple(
            v * (s.mirror_length / 2) ** i / (i + 1) * s.mirror_radius ** (j + k)
            for s, v in ((low, a), (high, b))
        )

    def _combined(self, i, j, k):
        # All three coordinates of either body's mass distribution have reflection symmetry.
        lower = upper = F(0)
        for a in range(0, i + 1, 2):
            for b in range(0, j + 1, 2):
                for c in range(0, k + 1, 2):
                    weight = comb(i, a) * comb(j, b) * comb(k, c)
                    s0, s1 = self.slug(a, b, c)
                    lo, hi = self.mirror(i - a, j - b, k - c)
                    lower += weight * s0 * lo
                    upper += weight * s1 * hi
        return rounded((lower, upper), 10**48)

    def angular(self, i, j, k, radius, harmonic, upper_radius=None):
        """Real and imaginary intervals for the requested harmonic of u^ijk."""
        lower = [F(0), F(0)]
        upper = [F(0), F(0)]
        if k % 2 or (i + j - harmonic) % 2:
            return (F(0), F(0)), (F(0), F(0))
        for a in range(i % 2, i + 1, 2):
            for b in range(j % 2, j + 1, 2):
                re, im = circle_coefficient(a, b, harmonic)
                if not (re or im):
                    continue
                lo, hi = self.combined(i - a, j - b, k)
                r1 = radius if upper_radius is None else upper_radius
                moment = lo * radius ** (a + b), hi * r1 ** (a + b)
                weight = comb(i, a) * comb(j, b)
                for u, v in enumerate((re, im)):
                    lo, hi = scale(moment, weight * v)
                    lower[u] += lo
                    upper[u] += hi
        return (lower[0], upper[0]), (lower[1], upper[1])
