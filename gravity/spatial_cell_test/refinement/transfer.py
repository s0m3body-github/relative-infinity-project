"""Exact stationary time-edge susceptibility on the 26 modes of the two bodies."""

from functools import lru_cache
from collections import defaultdict
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat as Mat
from .dispersion import physical_at
from gravity.vacuum_wave.mesh import basis_rows
from gravity.vacuum_wave.certificate import matrix


def rest_frame(tilt):
    basis = matrix(basis_rows(tilt))
    for j in range(4):
        basis[0, j] /= 2
    metric = (
        basis
        * Mat([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
        * basis.transpose()
    )
    k2 = -metric[0, 0]
    spatial = Mat(
        [
            [metric[i, j] + metric[0, i] * metric[0, j] / k2 for j in range(1, 4)]
            for i in range(1, 4)
        ]
    )
    return k2, spatial


def restrict(terms, direction):
    coeff = defaultdict(Q)
    for k, v in terms.items():
        coeff[sum(a * b for a, b in zip(k, direction))] += v
    out = Poly([coeff[0]])
    prev, cur = Poly([2]), Poly([2, -1])
    for m in range(1, max(coeff) + 1):
        assert coeff[m] == coeff[-m]
        out += coeff[m] * cur
        prev, cur = cur, Poly([2, -1]) * cur - prev
    return out


@lru_cache(maxsize=None)
def susceptibility(tilt, direction):
    denominator = restrict(physical_at(tilt, 1), direction)
    cofactor = restrict(physical_at(tilt, 1, True), direction)
    assert denominator[0] == denominator[1] == cofactor[0] == 0
    denominator = Poly(denominator.coeffs()[2:])
    cofactor = Poly(cofactor.coeffs()[1:])
    k2, spatial = rest_frame(tilt)
    n = Mat(3, 1, list(direction))
    wave = (n.transpose() * spatial.inv() * n)[0, 0]
    origin = cofactor[0] / denominator[0]
    # The coordinate density has unit integral in logical volume. The proper
    # volume of that box is 1/(4*kappa).
    assert origin == -8 * k2**2 / wave, (origin, -8 * k2**2 / wave)
    return cofactor, denominator


def relative_transfer_bound(tilt, direction, max_x):
    num, den = susceptibility(tilt, direction)
    variation = num * (den[0] / num[0]) - den
    lower = abs(den[0]) - sum(
        abs(v) * max_x**j for j, v in enumerate(den.coeffs()) if j
    )
    if lower <= 0:
        raise ValueError("Refine the base grid to isolate the stationary denominator")
    return sum(abs(v) * max_x**j for j, v in enumerate(variation.coeffs())) / lower
