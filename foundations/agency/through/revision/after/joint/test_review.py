import unittest
from . import review as a


class Audit(unittest.TestCase):
    def test_rounding(self):
        z=a.algebra()
        self.assertLess(max(z["upper"]),a.LIMIT)
        self.assertAlmostEqual(z["critical"],a.plane.design()["critical"],places=7)

    def test_allocation(self):
        z=a.forecast(0.,.99)
        self.assertGreater(z["n"],0)
        self.assertLess(z["n"],a.forecast(0.,.99,wide=True)["n"])
        self.assertIsNone(a.forecast(0.,.98)["n"])
        self.assertIsNone(a.forecast(0.,.99,wire=.01)["n"])

    def test_nonbell_inputs(self):
        self.assertLess(a.independent(0),1e-10)
        self.assertLess(a.independent(128),1e-10)
