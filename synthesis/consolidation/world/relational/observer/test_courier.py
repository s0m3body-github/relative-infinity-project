import unittest
from . import courier as c


class Contacts(unittest.TestCase):
    def test_decisions(self):
        for r in (0,3,7,8,211,317,352):
            for mode in c.MODES:
                self.assertFalse(c.reduced(r,0,mode)["flags"])

    def test_errors(self):
        for mode,prob in (("plus5",.413176),("plus6",.552264),("alt6",0.),("aligned",.552264)):
            self.assertAlmostEqual(c.reduced(352,0,"short",mode)["pop"][0],prob,places=5)

    def test_front(self):
        for mode in c.MODES:
            a = c.front(mode)
            self.assertLess(a["latest_exit"],26)
            self.assertLess(a["last_tag"],a["output"]-1)
            self.assertFalse(a["flags"])

    def test_cuts(self):
        for elapsed,angle in [(-2,0),(0,.5),(2,1)]:
            self.assertAlmostEqual(c.fraction(elapsed),angle)
