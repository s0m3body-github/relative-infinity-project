"""Independent full-matrix replay of the isolated atom and its finite photon supply."""

from fractions import Fraction

import numpy as np

from .closure import population_interval
from ..angular import weight


def coupling(field):
    """Unit vector spherical components ordered q=-1,0,+1."""
    mat = np.zeros((5, 3), dtype=complex)
    for col, m in enumerate((-1, 0, 1)):
        for q in (-1, 0, 1):
            mat[m + q + 2, col] = field[q + 1] * np.sqrt(float(weight(1, m, q)))
    return mat


def propagator(generator, angle):
    eig, vec = np.linalg.eigh(generator)
    return (vec * np.exp(-1j * angle * eig)) @ vec.conj().T


def verify():
    # The complex vector has three nonzero spherical components in this basis.
    field = np.array([1, 1j, 1j]) / np.sqrt(3)
    helicity2 = 1 - abs(field[1] ** 2 - 2 * field[0] * field[2]) ** 2
    assert abs(helicity2 - 4 / 9) < 1e-14
    for vector, u2 in ((field, "4/9"), ([0, 1, 0], 0), ([1, 0, 0], 1)):
        excite = np.zeros((8, 8), dtype=complex)
        excite[3:, :3] = coupling(vector)
        excited = np.diag([0] * 3 + [1] * 5)
        for n in (0, 1, 3):
            dim = n + 1
            # Finite Fock basis 0..n. Starting at |lower,n> never reaches n+1.
            destroy = np.diag(np.sqrt(np.arange(1, dim)), k=1)
            total = np.kron(excited, np.eye(dim)) + np.kron(
                np.eye(8), np.diag(np.arange(dim))
            )
            joint = np.kron(excite, destroy)
            joint = joint + joint.conj().T
            assert np.allclose(joint @ total, total @ joint, atol=1e-13, rtol=0)
            columns = np.eye(8 * dim)[:, [j * dim + n for j in range(3)]]
            for turns in ("1/4", "-2/7"):
                angle = 2 * np.pi * float(Fraction(turns))
                u = propagator(joint, angle)
                after = u @ columns
                prob = (np.abs(after) ** 2).reshape(8, dim, 3).sum(axis=2) / 3
                pe = prob[3:].sum()
                assert abs(pe + prob.sum(axis=0) @ np.arange(dim) - n) < 5e-14
                assert (
                    np.max(np.abs(propagator(joint, -angle) @ after - columns)) < 1e-13
                )
                lo, hi = population_interval(turns, u2, n, "1e-9")
                assert float(lo) - 1e-14 <= pe <= float(hi) + 1e-14
                if n == 1:
                    atom = propagator(excite + excite.conj().T, angle)
                    assert abs(np.sum(np.abs(atom[3:, :3]) ** 2) / 3 - pe) < 5e-14
    print(
        "18 full-field matrix comparisons, including empty, one- and three-photon supplies, passed."
    )


if __name__ == "__main__":
    verify()
