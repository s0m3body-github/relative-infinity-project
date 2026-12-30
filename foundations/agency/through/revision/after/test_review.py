import unittest
from . import review as a


class Audit(unittest.TestCase):
    def test_tied_addresses(self):
        for s in (0,1,7,18,32):
            self.assertEqual(a.selected(s),a.delivery.after(32,s,8,True))

    def test_ceiling(self):
        z=a.algebra()
        self.assertLess(z["tangent"],z["joint"])
        self.assertGreater(z["ideal"],z["joint"])
        self.assertAlmostEqual(z["joint"],a.latch.bounds(.419)["edge"])
        self.assertAlmostEqual(z["weight"],.419,places=4)

    def test_counts(self):
        r=a.budget(a.F(0))
        self.assertEqual(r["n"],3078763)
        self.assertLess(r["edge"],r["score"])

    def test_disturbance(self):
        with self.assertRaises(ArithmeticError):
            a.same({"fitted":0.001},{"fitted":0.01})
