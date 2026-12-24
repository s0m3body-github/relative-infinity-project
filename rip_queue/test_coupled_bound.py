from importlib.util import find_spec
import unittest
import numpy as np
from . import coupled_bound as cb


@unittest.skipUnless(find_spec("flint"), "python-flint needed for interval arithmetic")
class CoupledBound(unittest.TestCase):
    def test_many_arcs_in_one_detector(self):
        rng = np.random.default_rng(1340)
        b = (rng.normal(size=(3, 24)) + 1j * rng.normal(size=(3, 24))) * 0.02
        y = np.array([0.3, 1, 0.4j])
        r = rng.uniform(0.01, 1.3, 24)
        d, l = cb.proposal(y, b, r)
        upper = cb.verify_spin(y, b, r, d, l)
        points = y + ((np.exp(1j * rng.uniform(-r, r, (5000, len(r)))) - 1) @ b.T)
        self.assertLessEqual(max(np.sum(abs(points) ** 2, axis=1)), upper)
        with self.assertRaises(ArithmeticError):
            cb.verify_spin(y, b, r, d * 1e-8, l)
        with self.assertRaises(ValueError):
            cb.verify_spin(y, b, r, d, -np.ones_like(l))
