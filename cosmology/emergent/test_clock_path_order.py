"""Check the follow-up without fitting any response in the new panel."""
import unittest
from . import clock_path_order as p


class Curve(unittest.TestCase):
    def test_previous(self):
        z = p.first()
        self.assertFalse(z["flags"])
        self.assertAlmostEqual(float(z["panels"]["C"]["0.01"]["high"]["curve"]),4.08252e-18,delta=1.e-23)
        self.assertLess(float(z["panels"]["C"]["0.08"]["high"]["curve"]),8.32e-11)

    def test_independent_inputs(self):
        for k in p.NOVEL:
            self.assertNotIn(k,p.first()["panels"]["C"])

    def test_two_normalizations(self):
        r = p.collapse()
        self.assertAlmostEqual(r["flat_base"]["4096"]["mean"]["leading"],.48015,delta=.001)
        self.assertTrue(163.<r["soft_matched"]["4096"]["mean"]["next"]<165.)
