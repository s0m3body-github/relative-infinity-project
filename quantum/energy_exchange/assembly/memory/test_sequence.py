"""A change in a later response must pass through the retained physical bit."""
import unittest
import numpy as np
from . import sequence as q


class Sequence(unittest.TestCase):
    def test_constant(self):
        for p in (0., .05, .73, 1.):
            for n in (1, 2, 8, 1024):
                acc = q.track(p, n, 1., 0., 0.)
                self.assertAlmostEqual(acc, 1-.5*(1-p/2)**n)
                self.assertAlmostEqual(q.track(p, n, 0., 0., 0.), .5)
                self.assertAlmostEqual(q.track(p, n, 1., .5, 0.), .5)
                self.assertAlmostEqual(q.track(p, n, 1., 0., .5), .5)

    def test_switch_and_erase(self):
        z = q.controls("far-55-4")
        self.assertAlmostEqual(z["plain"]["accuracy"], .5)
        self.assertGreater(z["learned"]["accuracy"], .95)
        self.assertLess(z["learned"]["next"], z["plain"]["next"])
        self.assertGreater(z["flipped"]["next"], z["plain"]["next"])
        for field in z["plain"]:
            self.assertAlmostEqual(z["matched"][field], z["learned"][field])
            self.assertAlmostEqual(z["shuffled"][field], z["plain"][field])
        self.assertGreater(z["learned"]["pair"], z["plain"]["pair"])

    def test_loss_account(self):
        r = q.stopped("on-55-32", 1024)
        self.assertAlmostEqual(sum(r), 1.)
        self.assertGreater(r[2], 0.)

    def test_exhaustion(self):
        for v in (0., .6, 1.):
            self.assertLess(q.exhaust(.31, v, .03, .07, 4), 1e-12)

    def test_complete_match(self):
        for h in (0, 1):
            for m in (0, 1):
                np.testing.assert_allclose(q.matrix(h, .1, 1., 0., 0.)[:, m],
                                           q.matrix(h, .1, 1., 0., 0.)@np.eye(2)[m])
