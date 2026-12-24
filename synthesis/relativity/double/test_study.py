import math
import unittest
from . import study as s, orbit as o


class Structure(unittest.TestCase):
    def test_truncated_law(self):
        r = s.star(
            "stress", "uniform", 140, 4096, dict(o.controls("common"), **o.TRUNCATED)
        )
        self.assertLess(r["z"]["decay"], -2.0)
        self.assertLess(abs(r["z"]["spin_breton"]), 1.0)
        self.assertEqual(r["q"]["second"], 0.0)
        self.assertAlmostEqual(
            r["q"]["decay"], r["q"]["quadrupole"] + r["q"]["spin_loss"]
        )
        self.assertGreater(abs(r["q"]["drag"]), 0.0008)

    def test_self_consistency(self):
        row = s.star("stress", "smooth", 120, 512, o.controls("common"))
        self.assertTrue(0.8 < row["i38"] < 2.0)
        self.assertLess(row["error"], 1e-10)
        self.assertLess(row["balance"], 1e-12)
        self.assertLess(max(abs(row["z"][k]) for k in o.MAIN), 2.0)
        self.assertGreater(abs(row["z"]["spin_iterative"]), 2.0)
        self.assertLess(row["clock"][0], 1)
        self.assertGreater(row["clock"][1], 1)
        self.assertLess(row["flux"][0], 1)
        self.assertGreater(row["flux"][1], 1)
        self.assertNotEqual(
            row["q"]["decay"],
            s.star("bare", "smooth", 120, 512, o.controls("common"))["q"]["decay"],
        )

    def test_blind(self):
        row = s.inverse(1.28)
        self.assertTrue(row["gamma"][0] <= 0.65 < row["gamma"][1] < 1.9)
        self.assertTrue(row["joint"][0] <= 0.65 < row["joint"][1])
        self.assertTrue(row["joint"][1] > 0.9)
        self.assertGreater(row["central_gamma"], 0.9)
        self.assertLess(
            abs(o.solve(1.28, angle=row["central_gamma"])["gamma"] - 384.045), 1e-8
        )

    def test_time_domain(self):
        q = o.solve(1.28)
        fine = s.time_domain(q, 2048)
        self.assertAlmostEqual(q["gamma"], fine["gamma"], delta=0.0003)
        self.assertAlmostEqual(q["quadrupole"], fine["quadrupole"], delta=2e-12)
        self.assertAlmostEqual(q["range"], fine["range"], delta=1e-12)
        self.assertLess(
            abs(q["gamma"] - fine["gamma"]),
            abs(q["gamma"] - s.time_domain(q, 128)["gamma"]),
        )

    def test_missing(self):
        with self.assertRaises(ValueError):
            s.reduce([])
