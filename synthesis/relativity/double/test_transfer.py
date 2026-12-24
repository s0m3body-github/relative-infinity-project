import unittest
from . import orbit as o
import numpy as np


class Calibration(unittest.TestCase):
    def test_equivalent(self):
        for i in [1.28, 1.48]:
            q = o.solve(i)
            vector = o.solve(np.array([i]), mp=np)
            for k in q:
                np.testing.assert_allclose(q[k], vector[k], rtol=3e-13)

    def test_sweep(self):
        from . import transfer as t

        row = t.scan("stress", "smooth", 120, size=512)
        self.assertEqual(row["trials"], 129)
        self.assertEqual(row["pass_count"], 129)
        self.assertLess(row["table_error"], 2e-8)
        self.assertLess(row["orbit_error"], 1e-10)
        self.assertLess(row["blind_limit"][0], 1.9)
        self.assertGreater(row["blind_limit"][0], 0.9)
        self.assertEqual(row["common_eclipse_tight"], 0)
        self.assertTrue(row["clock"][0] < 1 < row["clock"][1])
        self.assertTrue(row["flux"][0] < 1 < row["flux"][1])
        with self.assertRaises(ValueError):
            t.reduce([])
