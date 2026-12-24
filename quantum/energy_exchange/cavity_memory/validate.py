"""Exact ambiguity of a summed current and an independent atom–field density-matrix check."""

from fractions import Fraction as Q
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from simulator.local import rotation
from .model import advance, doublet


def counterexample():
    # Equal weights in the emission sectors n=0 and 3. Both reduced states are identical.
    omega = [1, 2]
    results = []
    for sign in (-1, 1):
        ys = [Q(sign), -Q(sign, 2)]
        assert all(abs(y) <= 1 for y in ys)
        assert sum(f * y for f, y in zip(omega, ys)) == 0
        imbalance = (
            sum(advance(Q(0), y, rotation(Q(f, 4)))[0] for f, y in zip(omega, ys)) / 2
        )
        results.append((1 - imbalance) / 2)
    assert results == [Q(1, 4), Q(3, 4)]


def check_full_space():
    # Arbitrary complex photon-number amplitudes in a small cavity, initially excited atom.
    p = np.array([0.13, 0.26, 0.07, 0.54])
    nmax = len(p) + 1
    ident = np.eye(nmax)
    a = np.diag(np.sqrt(np.arange(1, nmax)), 1)
    lower = np.array([[0, 1], [0, 0]])
    h = np.kron(lower.T, a) + np.kron(lower, a.T)
    excited = np.kron(np.diag([0, 1]), ident)
    ground = np.eye(2 * nmax) - excited
    ket = np.r_[
        np.zeros(nmax), np.sqrt(p) * np.exp(1j * np.array([0.2, -0.8, 1.2, 2.1])), 0
    ]
    coherent = np.outer(ket, ket.conj())
    number_mixture = np.diag(np.diag(coherent))
    a1, a2 = Q(3, 11), Q(7, 19)
    u1 = expm(-1j * pi * float(a1) * h)
    u2 = expm(-1j * pi * float(a2) * h)
    expected = p @ np.array([doublet(a1, a2, n + 1, bits=34) for n in range(len(p))])
    for rho in (coherent, number_mixture):
        at_cut = u1 @ rho @ u1.conj().T
        erased = excited @ at_cut @ excited + ground @ at_cut @ ground
        np.testing.assert_allclose(erased.diagonal(), at_cut.diagonal())
        for i, r in enumerate((at_cut, erased)):
            final = u2 @ r @ u2.conj().T
            observed = (2 * np.trace(excited @ final) - 1).real
            assert abs(observed - expected[i]) < 1e-9


if __name__ == "__main__":
    counterexample()
    check_full_space()
    print(
        "Exact 1/4 versus 3/4 witness and full-state coherent/mixture comparisons passed."
    )
