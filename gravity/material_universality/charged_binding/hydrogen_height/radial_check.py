"""Finite-difference Coulomb wavefunction with a local exponential potential."""

import numpy as np
from scipy.linalg import eigh_tridiagonal

from .response import hyperfine_interval


def log_density_derivative(b, step, strength=0.001, outer=24):
    r = np.arange(1, round(outer / step)) * step
    off = np.full(len(r) - 1, -0.5 / step**2)

    def density(epsilon):
        diagonal = 1 / step**2 - 1 / r + epsilon * np.exp(-b * r)
        _, vectors = eigh_tridiagonal(diagonal, off, select="i", select_range=(0, 0))
        psi = vectors[:, 0] / (np.sqrt(step) * r)
        value = np.polynomial.polynomial.polyfit(r[:6], psi[:6], 5)[0]
        return value**2

    return (np.log(density(strength)) - np.log(density(-strength))) / (2 * strength)


if __name__ == "__main__":
    for b in (2, 4, 8):
        print(
            b,
            float(hyperfine_interval(b)[0]),
            *[log_density_derivative(b, h) for h in (0.04, 0.02, 0.01)],
        )
