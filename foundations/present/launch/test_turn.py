"""A displaced target sees a different carrier phase."""
import unittest
from .turn import model, flux, solution


class Turns(unittest.TestCase):
    def test_force(self):
        for d in (56, 144):
            force = model(d, .2, -.8, .4, False)
            self.assertLess(force(0, 0, 0), 0)
            self.assertGreater(force(0, 2, 0), 0)
            self.assertEqual(force(d, 1, .2), 0)
            self.assertAlmostEqual(flux(d, 2), flux(d, -2))

    def test_symmetry(self):
        for drag in (False, True):
            a = solution(144, -.8, .4, drag, 4)
            b = solution(144, .8, .4, drag, 4)
            self.assertAlmostEqual(a+b, 0.)
            self.assertEqual(solution(144, 0., .4, drag, 4), 0.)
