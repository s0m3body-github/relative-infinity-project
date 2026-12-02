"""Coherent exchange on a finite path with real delivered energies.

H/h = energy_unit * A, with integer site shifts and real integer bond weights.
With no weights supplied A has unit entries on adjacent sites. Quadratures
are integer weights with a shared normalization. Time is measured locally.
"""

from fractions import Fraction as Q
from math import factorial
from typing import NamedTuple

from gravity.static_fields.finite_gravity import rational
from .local import pi_interval


class PathState(NamedTuple):
    real: list
    imag: list
    denominator: int
    weight_divisor: int
    observable_error: Q

    def probability(self, site):
        return Q(self.real[site] ** 2 + self.imag[site] ** 2, self.weight_divisor)

    def weights(self):
        return [a * a + b * b for a, b in zip(self.real, self.imag, strict=True)]


def adjacent(values):
    return [a + b for a, b in zip([0] + values[:-1], values[1:] + [0], strict=True)]


def _operator(size, diagonal, bonds):
    if size < 2:
        raise ValueError("An exchange path needs at least two sites")
    if diagonal is None and bonds is None:
        return adjacent, 1 if size == 2 else 2
    sites = [0] * size if diagonal is None else list(diagonal)
    links = [1] * (size - 1) if bonds is None else list(bonds)
    if len(sites) != size or len(links) != size - 1:
        raise ValueError("Supply one shift per site and one coupling per edge")
    if any(type(v) is not int for v in (*sites, *links)):
        raise TypeError(
            "Express all energies as integer multiples of the supplied energy unit"
        )
    left, right = [0] + links, links + [0]
    bound = max(
        abs(d) + abs(l) + abs(r) for d, l, r in zip(sites, left, right, strict=True)
    )

    def action(values):
        result = [shift * value for shift, value in zip(sites, values, strict=True)]
        for i, coupling in enumerate(links):
            result[i] += coupling * values[i + 1]
            result[i + 1] += coupling * values[i]
        return result

    return action, bound


def at_angle(preparation, x, degree):
    """Taylor action at a rational hopping angle, including its unitary remainder."""
    action, bound = _operator(len(preparation[0]), None, None)
    return _series(preparation, x, degree, action, bound)


def _series(preparation, x, degree, action, bound):
    if type(degree) is not int or degree < 0:
        raise ValueError("Use a nonnegative integer degree")
    start_re, start_im = map(list, preparation)
    if len(start_re) < 2 or len(start_re) != len(start_im):
        raise ValueError("Supply both quadratures of a path with at least two sites")
    if any(type(v) is not int for vector in (start_re, start_im) for v in vector):
        raise TypeError("Express the two quadratures as integer weights on one scale")
    norm = sum(a * a + b * b for a, b in zip(start_re, start_im, strict=True))
    if not norm:
        raise ValueError("A preparation must have nonzero norm")
    x = rational(x)
    re, im = start_re, start_im
    den = 1
    for k in range(degree, 0, -1):
        den *= k * x.denominator
        re, im = (
            [
                den * a + x.numerator * b
                for a, b in zip(start_re, action(im), strict=True)
            ],
            [
                den * a - x.numerator * b
                for a, b in zip(start_im, action(re), strict=True)
            ],
        )
    radius = abs(x) * bound
    error = radius ** (degree + 1) / factorial(degree + 1)
    return PathState(re, im, den, den * den * norm, error * (2 + error))


def propagate(
    preparation,
    energy_unit,
    local_interval,
    *,
    diagonal=None,
    bonds=None,
    bits=36,
    degree=None
):
    """Return exp(-2πi energy_unit Δτ A) acting on the preparation.

    The error bounds any expectation with operator norm ≤1 on the normalized
    input. An explicit Taylor degree reports its achieved bound. Otherwise the
    requested tolerance is met by increasing the degree.
    """
    if type(bits) is not int or bits < 1:
        raise ValueError("Use a positive integer precision")
    action, norm_bound = _operator(len(preparation[0]), diagonal, bonds)
    cycles = rational(energy_unit) * rational(local_interval)
    if len(preparation[0]) == 2 and diagonal is None and bonds is None:
        cycles -= round(cycles)  # both eigenvalues of the dimer are integers
    # At the default precision retain the original register's angle enclosure.
    guard = max(0, bits - 36) + max(0, (norm_bound - 1).bit_length() - 1)
    magnitude = (abs(cycles.numerator) // cycles.denominator).bit_length()
    lo, hi = pi_interval(max(50, bits + magnitude + norm_bound.bit_length() + 8))
    scale = 10**12 << guard
    x = Q(round(cycles * (lo + hi) * scale), scale)
    dx = max(abs(x - 2 * cycles * p) for p in (lo, hi))
    angle_error = 2 * norm_bound * dx
    if degree is None:
        target = Q(1, 1 << bits)
        radius = norm_bound * abs(x)
        degree, term = 0, radius
        while term * (2 + term) + angle_error > target:
            degree += 1
            term *= radius / (degree + 1)
    state = _series(preparation, x, degree, action, norm_bound)
    return state._replace(observable_error=state.observable_error + angle_error)


def dimer_quadratures(hopping, local_interval, bits=36):
    """Population difference and signed exchange coherence from one occupied end."""
    state = propagate(([1, 0], [0, 0]), hopping, local_interval, bits=bits)
    cosine = state.probability(0) - state.probability(1)
    sine = Q(-2 * state.real[0] * state.imag[1], state.weight_divisor)
    return cosine, sine
