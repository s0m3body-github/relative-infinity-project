import unittest
from . import switch as a


class Switch(unittest.TestCase):
    def test_operator(self):
        for n in (1,2,5):
            z=a.check(n,n)
            self.assertLess(z["operator"],1e-10)
            self.assertLess(z["state"],1e-10)
            self.assertGreater(z["rotations"],.001)
            self.assertGreater(z["diagonal"],.001)

    def test_decoy(self):
        z=a.paths(.821)
        self.assertAlmostEqual(z["ordinary"],z["honest"])
        self.assertAlmostEqual(z["spare"],z["honest"]/2)
        self.assertAlmostEqual(z["key"],z["honest"])
        self.assertAlmostEqual(z["lost"],0.)
        self.assertGreater(z["key"],2.)

    def test_bell(self):
        self.assertAlmostEqual(a.paths(0.)["honest"],8**.5)
        self.assertAlmostEqual(a.paths(1.)["honest"],2**.5)
