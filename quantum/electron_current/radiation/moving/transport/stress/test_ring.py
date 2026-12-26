"""Adverse controls on a signed measurement. Do not select by energy ordering."""
import unittest
from .spectrum import Ring


class SpectralTest(unittest.TestCase):
    def test_periods_and_origin(self):
        for n,r in ((11,32),(12,31)):
            with self.assertRaises(ValueError):
                Ring(2.5,n,r)
        run = Ring(2.5,12,32)
        plus, minus = [run.solve(e,"bare") for e in (.001,-.001)]
        self.assertGreater(plus["even"], plus["odd"])
        self.assertAlmostEqual(plus["even"],minus["odd"], delta=1e-9)
        self.assertAlmostEqual(plus["odd"],minus["even"], delta=1e-9)

    def test_common_flat_pole_opposite_signs(self):
        run = Ring(2.65,12,64)
        flat = run.solve(0.,"bare")
        self.assertAlmostEqual(flat["even"],flat["odd"],delta=1e-9)
        self.assertAlmostEqual(flat["even"],run.solve(0.,"half")["even"],delta=1e-9)
        for version,sign in (("bare",-1),("half",1)):
            row = run.solve(.001,version)
            self.assertGreater(sign*(row["even"]-row["odd"]),0.)
            self.assertGreater(row["threshold"],max(row["even"],row["odd"]))
            self.assertGreater(row["margin"],0.)
