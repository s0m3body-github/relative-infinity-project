"""Preserve the outgoing boundary when factoring a real interior."""

import unittest
import numpy as np
from . import g_inner as m


class Interior(unittest.TestCase):
    def test_complex_boundary(self):
        for size in (45, 311, 602):
            rng = np.random.default_rng(size)
            a = rng.normal(size=(size, size))
            a = a + a.T + 0j
            t = np.arange(4, size, 5)
            b = rng.normal(size=(len(t), len(t)))
            a[np.ix_(t, t)] += 1j * (b + b.T)
            rhs = rng.normal(size=(size, 4)) + 1j * rng.normal(size=(size, 4))
            y = m.solve(a.copy(order="F"), rhs)
            np.testing.assert_allclose(
                y, np.linalg.solve(a, rhs), atol=2.0e-10, rtol=1.0e-10
            )
            np.testing.assert_allclose(a @ y, rhs, atol=1.0e-10, rtol=0.0)

    def test_no_loss_of_imaginary_terms(self):
        a = np.diag(np.arange(1.0, 9.0)).astype(complex)
        a[0, 7] = a[7, 0] = 1j
        y = np.eye(8)[:, 0:1].astype(complex)
        np.testing.assert_allclose(a @ m.solve(a.copy(order="F"), y), y, atol=1.0e-12)

    def test_closed(self):
        a = np.diag([1.0, -2.0, 1.0]).astype(complex)
        y = np.ones((3, 1), complex)
        np.testing.assert_allclose(a @ m.solve(a.copy(order="F"), y), y)
