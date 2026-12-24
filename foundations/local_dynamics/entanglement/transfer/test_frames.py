"""Invariant controls for the diagnostic device circuit."""
import unittest
import numpy as np
from . import frames as f


class ReceiverCheck(unittest.TestCase):
    def test_perfect_preparation(self):
        for selected in (False, True):
            v, chance = f.transfer(f.pair([1.,1.,1.]), f.pair([1.,1.,1.]), selected, False)
            np.testing.assert_allclose(v, np.ones(6), atol=1e-12)
            np.testing.assert_allclose(chance, .25 if selected else 1., atol=1e-12)

    def test_scrambled_end(self):
        for side in range(2):
            links = [f.pair([1.,1.,1.])]*2
            links[side] = np.eye(4)/4
            v, _ = f.transfer(*links, True, False)
            np.testing.assert_allclose(v, .5, atol=1e-12)

    def test_orientation_invariant_channel(self):
        links = [f.pair([x]*3) for x in (.6, .7)]
        v, _ = f.transfer(*links, True, False)
        np.testing.assert_allclose(v, (1+.6*.7)/2, atol=1e-12)

    def test_probability(self):
        for rho in f.source():
            np.testing.assert_allclose(rho.trace(),1.,atol=1e-12)
            self.assertGreaterEqual(np.linalg.eigvalsh(rho).min(), -1e-12)
        for group in f.READOUT:
            for i in range(4):
                self.assertAlmostEqual(sum(f.prob(i,j,group) for j in range(4)), 1.)

    def test_original_defect(self):
        self.assertLess(f.receiver.comparison()["tests"]["pooled_Z"]["six"]["X"]["delta"], -.1)
