"""Exact finite rotation and phase erasure checks, and a numerical inverse check."""

from fractions import Fraction as Q

import numpy as np

from .analyse import inversion


def check():
    # z = pA - pB; y = 2 Im(rho_AB). A quarter-turn maps (z,y) to (-y,z).
    for y in (1, -1):
        z = 0
        p_b = Q(1 - z, 2)
        next_z, next_y = -y, z
        assert p_b == Q(1, 2)
        assert Q(1 - next_z, 2) == (1 if y == 1 else 0)
        assert z * z + y * y == next_z * next_z + next_y * next_y
    # The equatorial +/- preparations have equal energy and opposite coherences.
    # The |+> analyser probability is (rho00+rho11)/2 + Re rho01.
    for coherence, expected in [(Q(1, 2), 1), (Q(-1, 2), 0), (Q(0), Q(1, 2))]:
        p = (Q(1, 2) + Q(1, 2)) / 2 + coherence
        assert p == expected
    theta = np.linspace(-11 * np.pi, 11 * np.pi, 501)
    for k in np.linspace(0, 1, 21):
        phi = theta - k / (4 + 2 * k) * np.sin(2 * theta)
        assert np.max(np.abs(inversion(phi, k) - np.cos(theta))) < 1e-12
    print("Exact quarter-turn and analyser checks, and finite phase inversion passed.")


if __name__ == "__main__":
    check()
