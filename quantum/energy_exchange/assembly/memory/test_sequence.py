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

    def test_condition_on_source(self):
        x = q.matrix(0, .1, .6, .03, 0)
        # With H=0 the even fractions are .8 and .2 for the two visitor colours.
        y = np.array([[.96, .01], [.04, .99]])
        y = np.array([[.97, .03], [.03, .97]])@y
        np.testing.assert_allclose(x, y)
        np.testing.assert_allclose(q.matrix(1, .1, .6, .03, 0), x[::-1, ::-1])

    def test_normalization_after_a_long_run(self):
        for key in q.archive("writes.json"):
            if key != "tests":
                p = q.source(key)[0]["even"]["mark"]
                for start in (0., .5, 1.):
                    self.assertTrue(0 <= q.track(p, 16384, 1., 0., 0., start) <= 1)
