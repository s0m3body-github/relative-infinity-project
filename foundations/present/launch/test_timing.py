"""A displaced centre and an opposing velocity are different readings."""
import unittest
import numpy as np
from .timing import centres, check


class ChargeMotion(unittest.TestCase):
    def test_fixed_cuts(self):
        x = np.arange(-18, 19)
        q = np.where(x == 3, 3., np.where(x == 10, 1., 0.))
        self.assertEqual(centres(x, q), [3., 4.75, 4.75])
        self.assertEqual(centres(x, q[::-1]), [-3., -4.75, -4.75])
        self.assertEqual(centres(x, 0*q), [None]*3)

    def test_reflection(self):
        z = dict(velocity=1., core=[1., 2., 3.], matter=-2., error=-.1)
        self.assertTrue(check(z, -1))
        self.assertFalse(check(z, 1))
        self.assertFalse(check(dict(z, velocity=None), -1))
        self.assertFalse(check(dict(z, core=[-1., 2., 3.]), -1))
