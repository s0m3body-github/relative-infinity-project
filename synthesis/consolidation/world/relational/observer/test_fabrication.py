import unittest
from . import fabrication as f


class Fabrication(unittest.TestCase):
    def test_strict(self):
        for r in f.RADII:
            self.assertEqual(f.margin(f.J,r)>0,r<=4.5)
        self.assertEqual(f.margin(f.J,f.E*10**6),0)

    def test_signed(self):
        for sign in (-1,1):
            self.assertFalse(f.contact(4.5,sign,sign)["flags"])
            self.assertEqual(f.contact(5,sign,sign)["branch"],-sign)

    def test_nominal(self):
        self.assertGreater(f.gap(f.J,0,10),f.U//5)
        self.assertLess(f.shared(5,24)["span"],.2)
