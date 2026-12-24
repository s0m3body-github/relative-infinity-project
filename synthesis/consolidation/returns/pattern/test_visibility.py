"""Controls for the separate aperture, current and detector comparisons."""
import unittest
import numpy as np
from . import visibility as v
from . import outgoing as o
from .review import read


class Visibility(unittest.TestCase):
    def test_isolated_profile(self):
        for velocity in (-.36743, 0., .36743):
            n, q = 128, .251682199
            x = o.g.m.grid(n, 32)
            s = velocity / np.sqrt(1 - velocity**2)
            rho = np.sum(abs(o.g.wave(x, q/4, s, 0.))**2, axis=0)
            for radius in (24, 32):
                y = rho[abs(x) <= radius]
                self.assertAlmostEqual((y.sum()-y[0]/2-y[-1]/2)/n,
                                       v.aperture(q, velocity, radius), places=7)
            self.assertAlmostEqual(v.aperture(q, velocity, 500), q)

    def test_detector_thresholds(self):
        data = read("forecast")["groups"]
        for key, primary in (("11/3", False), ("15/27", True)):
            r = min(data[key]["predicted"], key=lambda a: a["Q"])
            self.assertGreater(r["Q"], .25)
            self.assertEqual(v.aperture(r["Q"], r["velocity"], 32) >= .25, primary)
            self.assertLess(v.aperture(r["Q"], r["velocity"], 24), .25)

    def test_flux_sign_and_forecast(self):
        n = 8
        z = np.zeros((2, 80*n+1), complex)
        z[0, 28*n], z[1, 52*n] = 2., 1.
        q, current = v.detectors(z, n)
        np.testing.assert_allclose(q[0], 2.5/n*100/2.4)
        np.testing.assert_allclose(current[0], 5*100/2.4)
        self.assertAlmostEqual(v.forecast(-.75, 0., 1.), .75)
        self.assertAlmostEqual(v.forecast(-.75, 2., 1.), .5)
        self.assertIsNone(v.forecast(1., 0., 1.))
        self.assertIsNone(v.forecast(-2., 0., 1.))

    def test_linear_projection(self):
        readings = np.array([[10., 3., 4.], [6., 4., -3.]])
        p = v.orthogonal(readings[0])
        np.testing.assert_allclose(v.pair(readings[0], p), [10., 10.])
        np.testing.assert_allclose(v.pair(readings[1], p), [1., 11.])
