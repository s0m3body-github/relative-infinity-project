"""Symmetry and transfer across two ways of preparing balanced radiation."""
import unittest
import numpy as np
from .push import Trial
from .phase import pair, account, scatter, forecast


class Phase(unittest.TestCase):
    def test_equal_budgets(self):
        c = Trial(16, g=3)
        for group in ("plus", "minus", "even", "odd", "distinct"):
            before, now = pair(c, group)
            z = account(c, before, now)
            self.assertLess(abs(z["P"]), 1.e-10)
            self.assertLess(abs(z["light"]-c.energy), .001)

    def test_unitary(self):
        k = np.array([-.8, -.2, .2, .8])
        for g in (0., 1., 3., 10.):
            r, t = scatter(k, .4, 1, g, 16)
            np.testing.assert_allclose(abs(t)**2+abs(r)**2, 1, atol=1e-10)
            np.testing.assert_allclose((t*r.conj()).real, 0, atol=1e-10)
            np.testing.assert_allclose(t[:2], t[:1:-1].conj(), atol=1e-10)
            if not g:
                np.testing.assert_allclose(t, 1, atol=1e-8)
                np.testing.assert_allclose(r, 0, atol=1e-8)

    def test_absence(self):
        self.assertLess(abs(forecast(.4, 1, 0, 56, 16)["kick"]), 1.e-8)
