"""Frozen predictions for a harmonic spatial conformal factor."""

import unittest
import math
from gravity.orbits.s2_redshift.centre import dynamics as d, field


class Exterior(unittest.TestCase):
    def test_derivatives_and_normalisation(self):
        self.assertEqual(d.local("harmonic", 0.0), (1.0, 1.0, 1.0, 1.0))
        for u in (1e-4, 0.2, 0.59):
            f, h, a, b = d.local("harmonic", u)
            self.assertAlmostEqual(f, d.local("exp", u)[0])
            self.assertAlmostEqual(math.sqrt(h), 1 + u / 2)
            for i, target in enumerate((-a, b)):

                def g(x):
                    return math.log(d.local("harmonic", x)[i])

                self.assertAlmostEqual(
                    (g(u + 1e-6) - g(u - 1e-6)) / 2e-6, target, places=8
                )

    def test_static_controls(self):
        u = (math.sqrt(17) - 3) / 2
        self.assertAlmostEqual(d.critical("harmonic")[0], 1 / u)
        out = field.controls("harmonic")
        self.assertEqual(len(out["ranges"]), 220)
        self.assertEqual(len(out["eclipses"]), 5)
        self.assertEqual([x["inside"] for x in out["shadow"]], [True, True])
        self.assertEqual(sum(x["inside"] for x in field.controls("exp")["shadow"]), 1)
        self.assertEqual(out["ranges"], field.controls("gr")["ranges"])
