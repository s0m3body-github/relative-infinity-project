import unittest
import numpy as np
from . import matched as m


class ForecastTests(unittest.TestCase):
    def test_strict_boundary_and_uncertainty(self):
        self.assertEqual(m.cost(2., 0., 1.), 0)
        self.assertEqual(m.cost(2., .1, 1.), None)
        self.assertEqual(m.cost(2.2, .1, 1.), 1)
        self.assertEqual(m.cost(1.9, .1, 1.), 0)

    def test_nonlinear_sign_and_switch(self):
        z = np.array([[2.+0j], [1.+0j]])
        np.testing.assert_allclose(m.rotate(z, 1/3, .125)[:,0],
                                   [2*np.exp(.25j), np.exp(.375j)])
        self.assertEqual(m.drive(0., True), 0.)
        self.assertEqual(m.drive(.5, True), 1.)
        self.assertEqual(m.drive(0., False), 1.)

    def test_stationary_calibration(self):
        for lam in (0., 1/3):
            run = m.solve(.85, 2., 0., lam, 32, 32)
            self.assertEqual(len(run["X"]), 65)
            np.testing.assert_allclose(run["charge"], 3.4, atol=1e-10, rtol=0.)
            self.assertLess(max(abs(run["X"])), 1.e-10)
            self.assertLess(max(abs(run["y"]-1)), 1.e-7)

    def test_reversal_control(self):
        c, a = m.analytic(.85, 2., .04, 1/3)
        self.assertGreater(c, 0)
        self.assertLess(a, 0)
        np.testing.assert_allclose(m.analytic(.85, 2., -.04, 1/3), [-c, -a])
        np.testing.assert_allclose(m.analytic(.85, 2., .04, 1/6), [c/2, a])

    def test_onset_and_reflection(self):
        # The full set of frozen cutoffs belongs in the score, not in a solver exit code.
        def difference(delta):
            return (m.solve(.85, 2., delta, 1/3, 32, 32)["X"]
                    -m.solve(.85, 2., delta, 0., 32, 32)["X"])
        pos = difference(.04)
        self.assertGreater(pos[8], 0.)
        np.testing.assert_allclose(pos, -difference(-.04), atol=1e-11, rtol=0.)

    def test_conflict_cover(self):
        d = np.array([[0., 0.],[1.,0.],[2.,0.],[3.,0.]])
        self.assertEqual(m.cover(d, .5), 2)
        self.assertEqual(m.cover(d, .49), 4)
        self.assertEqual(m.cover(d, 1.5), 1)

    def test_incomplete_precision(self):
        self.assertIsNone(m.onset(1., [1., 1.], [1.,1.])["pass"])
        self.assertFalse(m.onset(1., [-1., -1.], [0.,0.])["pass"])
        self.assertTrue(m.onset(1., [1., 1.], [0.,0.])["pass"])
