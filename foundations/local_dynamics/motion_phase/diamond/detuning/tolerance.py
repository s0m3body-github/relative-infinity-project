"""Numerical reach of the zero-detuning approximation on the previous time grid."""

from fractions import Fraction as Q

import numpy as np
from scipy.linalg import expm

from ..finite import intervals
from ..model import populations
from .closure import calibrated_params, evolve, population_bounds


def expansion(params, times):
    drive, field, _, a, g = map(float, params)
    terms = np.zeros((len(times), 2))
    basis = np.eye(8)

    def matrix(axial, offset):
        return (
            2 * np.pi * np.array([evolve(v, drive, axial, offset, g) for v in basis]).T
        )

    for n in [-1, 0, 1]:
        axial = field + n * a
        unperturbed = matrix(axial, 0)
        perturbation = matrix(axial, 1) - unperturbed
        # Coefficients in increasing powers of offset. Each layer is forced
        # by the preceding layer. Include up through the quadratic term.
        coupled = np.kron(np.eye(3), unperturbed) + np.kron(
            np.eye(3, k=-1), perturbation
        )
        initial = np.zeros(24)
        initial[:2] = [2 / 3, -1 / 3]
        for j, t in enumerate(times):
            result = expm(t * coupled) @ initial
            terms[j] += np.array([2 / 3 - result[0], -result[16]]) / 3
    return terms.T


def run():
    params = calibrated_params()
    drive, b, _, a, g = params
    times = np.arange(1, 101) * 0.008
    base, slope = expansion(params, times)
    for delta in ["0", ".05", ".15", ".25", ".5", "1", "2"]:
        q = Q(delta)
        bands = intervals(drive, b, a, g, offset=q)
        reference = populations([float(x) for x in [drive, b, delta, a, g]], times, [])[
            0
        ]
        assert all(float(lo) <= p <= float(hi) for p, (lo, hi) in zip(reference, bands))
        raw = np.max(abs(reference - base))
        corrected = np.max(abs(reference - base - float(q) ** 2 * slope))
        u, v = population_bounds(q, Q(4, 5))
        assert raw <= float(u) + 1e-12 and corrected <= float(v) + 1e-12
        print(
            delta,
            f"{raw:.7f}",
            f"{corrected:.7f}",
            f"{float(u):.7f}",
            f"{float(v):.7f}",
        )


if __name__ == "__main__":
    run()
