"""Predictions for the reader with real amplitudes."""
import unittest
from math import sqrt
import numpy as np
from . import reuse as r


class ReuseTest(unittest.TestCase):
    def test_disjoint(self):
        u = r.contact(-.1)
        np.testing.assert_allclose(u, [[0,0,1],[-1,0,0],[0,-1,0]],atol=1.e-10)

    def test_memory(self):
        u = r.contact(.41408477)
        z = r.sequence(u, "read", 6)
        np.testing.assert_allclose([j["action"] for j in z], r.PREDICTED, atol=1.e-4)

    def test_no_second_source(self):
        self.assertAlmostEqual(r.sequence(r.contact(-.14),"dark",2)[1]["action"],2.,places=9)

    def test_sign_control(self):
        u = r.contact(-.14)
        self.assertAlmostEqual(r.sequence(u,"flip",2)[1]["action"],2.,places=9)
        self.assertAlmostEqual(r.sequence(u,"perfect",2)[1]["action"],0.,places=9)

    def test_auxiliary_budget(self):
        z = r.sequence(r.contact(.4),"alternate",12)
        for j in z:
            self.assertLess(abs(j["residual"]),.00776)
            self.assertAlmostEqual(j["spent"]**2+j["residual"]**2,j["held"]**2,places=10)
