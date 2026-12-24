import math
import unittest
from . import radial as r


class PairReduction(unittest.TestCase):
    def test_vertex(self):
        for a in (0.01, 0.2, 0.5, 0.75, 0.999):
            eta = a * (1 - a)
            self.assertAlmostEqual(r.leading(eta, "relative"), 3.0)
            self.assertAlmostEqual(r.leading(eta, "external"), 3 - 8 * eta)
            self.assertAlmostEqual(r.leading(eta, "instant"), 3 + eta / 2)
            self.assertAlmostEqual(r.leading(eta, "linear"), 3.5)
            self.assertAlmostEqual(
                r.deformation(a), 3.5 * a * a + 6 * eta + 2 * (1 - a) ** 2
            )

    def test_reference(self):
        for a in (0.0, 0.1, 0.5, 0.52, 0.9, 1.0):
            for e in (0.01, 0.087777023, 0.61, 0.8):
                b = 1 - a
                d = 1 - e * e
                observed = (
                    3
                    / d
                    * (
                        (39 * a * a / 4 + 27 * b * b / 4 + 15 * a * b) / d
                        - (13 * a * a / 4 + b * b / 4 + 13 * a * b / 3)
                    )
                )
                self.assertAlmostEqual(r.second(a, e, "reference"), observed, places=11)
                self.assertAlmostEqual(
                    r.second(a, e, "alternate") - observed,
                    1.5 * a * b * (5 - d) / d**2,
                    places=11,
                )
            self.assertAlmostEqual(r.mass_coefficient(a), 3 - a * (1 - a) / 3)

    def test_integral(self):
        for law in r.LAWS:
            d = r.packet(law, 52, 10)
            self.assertLess(d["limit"]["second"], 1e-6)
            self.assertLess(d["limit"]["projection"], 1e-8)
            self.assertLess(d["limit"]["deformation"], 1e-8)
            self.assertLess(d["limit"]["apsis"], 1e-8)
            self.assertLess(d["limit"]["period"], 1e-8)

    def test_eccentric(self):
        d = r.packet("reference", 90, 80)
        self.assertLess(d["limit"]["second"], 1e-4)
        self.assertLess(d["limit"]["apsis"], 1e-7)
        with self.assertRaises(ValueError):
            r.reduce([])
