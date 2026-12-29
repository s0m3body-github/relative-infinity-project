from fractions import Fraction as F
import unittest

from .router import read, compare, deterministic, DATA
from .station import BASE, returns


class Router(unittest.TestCase):
    def test_inputs(self):
        for b in (F(1,2),F(1)):
            for name in "EDMU-":
                for i in (0,1):
                    self.assertEqual(read(b,name,i),tuple(F(v[i],BASE) for v in returns(b,name)))

    def test_physical(self):
        z = compare("1200","171","fixed_")
        self.assertGreater(z["gain"],0)
        self.assertGreater(z["cut_loss"],0)
        self.assertLess(z["tolerance"][0],z["weight"])
        self.assertGreater(z["tolerance"][1],z["weight"])

    def test_point(self):
        for k in ("1200","1400"):
            z = deterministic(k,"171")
            q = F(DATA[k]["records"]["171"]["pool_q"])
            self.assertLess(z["window"][0],q)
            self.assertGreater(z["window"][1],q)
