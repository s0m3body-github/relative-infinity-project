import unittest
import numpy as np
from . import beam


class Beam(unittest.TestCase):
    def test_dd(self):
        om, nu, e = 0.82, 0.52, 0.6
        a, b = beam.responses(om, nu, e)
        self.assertAlmostEqual(a, np.sin(om + nu) + e * np.sin(om))
        self.assertAlmostEqual(b, np.cos(om + nu) + e * np.cos(om))
        # Phase and transverse basis must both vary with true anomaly.
        self.assertAlmostEqual((a - e * np.sin(om)) ** 2 + (b - e * np.cos(om)) ** 2, 1)

    def test_projection(self):
        for solution in range(1, 5):
            p = beam.example(solution)
            t = np.array([58499.132033148, 59081.0])
            z = beam.vary(p, t)
            self.assertLess(abs(z["A"][0, 1]), 1e-10)
            self.assertLess(abs(z["B"][0, 1]), 1e-10)
            self.assertLess(abs(z["x"][0, 1]), 1e-10)
            self.assertLess(abs(z["e"][0, 1]), 1e-10)
            self.assertLess(float(z["xgw"][0]), 0)
            self.assertLess(float(z["egw"][0]), 0)
            self.assertLess(abs(float(z["egw"][0]) * 1e17 + 7.11657), 0.02)
            self.assertLess(abs(float(z["xgw"][0]) * 1e16 + 4.96227), 0.02)
            self.assertGreater(z["xlt"][0] * (1 if solution < 3 else -1), 0)
            self.assertLess(abs(p["theta"][0] - p["eps"][0] - p["observed"][0]), 1e-10)

    def test_published_rates(self):
        for k, (xl, xp) in enumerate(
            zip([1.65, 2.39, -1.97, -2.62], [4.6, 5.2, 3.7, 4.8]), 1
        ):
            t = beam.table_rates(k)
            self.assertAlmostEqual(t["xlt"], xl, delta=0.03)
            self.assertAlmostEqual(t["xgp"], xp, delta=0.4)
            self.assertLess(abs(t["xlt"] + t["xgw"] + t["xgp"]), 340.0)
            self.assertLess(abs(t["egp"] + t["egw"]), 23.0)
        with self.assertRaises(ValueError):
            beam.reduce([])

    def test_interpolation(self):
        q = beam.example(2)
        co = beam.coefficients(q)
        dates = np.linspace(*beam.SPAN, 333)
        w = beam.vary(q, dates)
        for k, y in zip(beam.NAMES, co[0]):
            np.testing.assert_allclose(
                np.polynomial.chebyshev.chebval(beam.scaled(dates), y),
                w[k][0],
                atol=1.0e-7,
            )
