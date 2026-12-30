import unittest
from . import plane as p


class Plane(unittest.TestCase):
    def test_writer(self):
        z=p.design()
        self.assertAlmostEqual(z["bound"],z["writer"],places=9)
        self.assertLess(z["b"],z["c"])
        self.assertAlmostEqual(z["bound"],p.END+z["b"]+p.C*z["c"])

    def test_threshold(self):
        z=p.evaluate(.821)
        self.assertGreater(z["v"],z["circle"])
        self.assertLess(z["v"],z["old"])
        self.assertGreater(min(z["weights"]),0.)
        self.assertLess(z["error"],1e-10)

    def test_cost(self):
        z=p.design()
        self.assertIsNone(p.budget(z,.98,0.))
        self.assertGreater(p.budget(z,.99,.001),p.budget(z,.99,0.))
        self.assertLess(z["range"],z["naive"])
