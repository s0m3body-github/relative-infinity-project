"""The stationary limits and the measured spin comparisons constrain the extension."""

import math
import unittest
from . import rotation as r
from gravity.compact_binary.strong_fall.moving_shell.stress import records


class Rotation(unittest.TestCase):
    def test_isolated_shell(self):
        for f in [0.2, 0.5, 0.95, 0.999999]:
            x = (1 - f) / (1 + f)
            predicted = r.solve([1], [(1 - f * f) / 2], [1])
            self.assertAlmostEqual(
                predicted.shift[0], 4 * x * (2 - x) / ((3 - x) * (1 + x))
            )
            self.assertAlmostEqual(predicted.mass[0], 1 - f)
            self.assertAlmostEqual(predicted.pressure[0], (1 - f) ** 2 / (4 * f))
        self.assertAlmostEqual(r.solve([1], [0.375], [1], "bare").shift[0], 4 / 7)
        with self.assertRaises(ValueError):
            r.solve([1], [0.5], [1])
        with self.assertRaises(ValueError):
            r.solve([1, 1], [0.1, 0.2], [1, 1])

    def test_work_and_reciprocity(self):
        radii = [1, 2, 4]
        masses = [0.1, 0.3, 0.4]
        a = r.solve(radii, masses, [1, 0, 0])
        b = r.solve(radii, masses, [0, 0, 1])
        self.assertAlmostEqual(a.inertia[2] * a.shift[2], b.inertia[0] * b.shift[0])
        c = r.solve(radii, masses, [1, 0, -a.flux[-1] / b.flux[-1]])
        self.assertAlmostEqual(c.flux[-1], 0)
        self.assertGreater(c.shift[0], 0.01)
        self.assertLess(c.balance, 1e-14)
        # Outer loading redshifts the inner material at fixed other proper masses.
        for i in range(3):

            def loaded(d):
                m = 0
                for j, (radius, mu) in enumerate(zip(radii, a.mass)):
                    mu += d * (i == j)
                    m += mu * (math.sqrt(1 - 2 * m / radius) - mu / (2 * radius))
                return m

            self.assertAlmostEqual(
                (loaded(1e-6) - loaded(-1e-6)) / 2e-6, a.lapse[i], places=8
            )

    def test_distributed(self):
        for c in [0.1, 0.3, 0.4]:
            n = r.continuum(c, "stress")
            lo = r.profile(c, "linear", "stress", 64)
            hi = r.profile(c, "linear", "stress", 512)
            self.assertLess(abs(hi["surface"] - n), abs(lo["surface"] - n) / 5)
            self.assertLess(hi["balance"], 1e-11)
        self.assertAlmostEqual(
            r.profile(1e-8, "uniform", "stress", 1000)["inertia"], 0.4, places=5
        )

    def test_observation(self):
        a, b = r.earth()["common"]
        self.assertTrue(0.995 < a < 1 < b < 1.005)
        orb = r.orbit(*records.AXES)
        self.assertAlmostEqual(
            orb["quadrupole"], records.double_reference(*records.AXES), places=11
        )
        self.assertLess(orb["quadrupole"], r.MEASURED - 2 * r.ERROR)
        case = r.compare(12, "smooth", "stress", 128, 1.9)
        self.assertGreater(case["inertia_38"], 0.5)
        self.assertLess(case["inertia_38"], 2.5)
        self.assertGreater(case["candidate"]["prediction"], orb["quadrupole"])
        self.assertTrue(case["overlap_b"])
        self.assertFalse(case["candidate"]["central_pass"])
        self.assertRaises(ValueError, r.reduce, [])
