"""Physical controls specified before using any reserved signals."""

import unittest
import numpy as np
from .. import fit, joint
from . import dynamics as d


class Dynamics(unittest.TestCase):
    def test_force_from_clock_and_ruler(self):
        for name in d.LAWS:
            u = 0.11
            f, h, a, b = d.local(name, u)
            x = d.local(name, u + 1e-6)
            y = d.local(name, u - 1e-6)
            self.assertAlmostEqual(a, -np.log(x[0] / y[0]) / 2e-6, 8)
            self.assertAlmostEqual(b, np.log(x[1] / y[1]) / 2e-6, 8)
            self.assertAlmostEqual(d.local(name, 0.0)[0], 1)
            self.assertAlmostEqual(d.local(name, 0.0)[1], 1)
            self.assertAlmostEqual(d.local(name, 0.0)[2], 1)

    def test_capture(self):
        self.assertAlmostEqual(d.critical("exp")[1], 2 * np.e, 12)
        self.assertAlmostEqual(d.critical("gr")[1], 3 * np.sqrt(3), 12)
        self.assertAlmostEqual(
            d.critical("reciprocal")[1], (11 + 5 * np.sqrt(5)) / 4, 12
        )
        self.assertAlmostEqual(d.critical("flat")[1], np.e, 12)

    def test_trajectory_invariants(self):
        for name in d.LAWS:
            z = d.plane(name, fit.START, 2e-12)(np.linspace(-2, 19, 90))
            mu = fit.START[0] * 1.0e6 * fit.SOLAR_GM
            r = np.hypot(*z[:2])
            f, h, *_ = d.local(name, mu / (r * fit.LIGHT**2))
            proper = np.sqrt(f**2 - h**2 * (z[2] ** 2 + z[3] ** 2) / fit.LIGHT**2)
            self.assertLess(np.ptp(f**2 / proper), 2e-12)
            ang = h * h * (z[0] * z[3] - z[1] * z[2]) / proper
            self.assertLess(np.ptp(ang) / abs(ang[0]), 2e-9)

    def test_early_data_only(self):
        a = joint.configuration("primary")
        before = d.solve(a, "exp")
        a.x[~a.a] += 100
        a.v[~a.b] -= 200
        after = d.solve(a, "exp")
        np.testing.assert_array_equal(before[2], after[2])
        self.assertEqual(len(before[2]), 29)
        self.assertTrue(4 < d.angular(before[0]) < 6)

    def test_weak_overlap(self):
        a = joint.configuration("primary")
        t = a.dates
        for model in ("gr", "exp"):
            x, y, v = d.traces(model, fit.START, t, 2e-12, "straight")
            old = fit.orbit(fit.START, t, 2e-12)
            self.assertLess(np.max(abs(x - old[0])), 0.003)
            self.assertLess(np.max(abs(y - old[1])), 0.003)
            self.assertLess(np.max(abs(v - old[2] - old[3])), 0.12)
