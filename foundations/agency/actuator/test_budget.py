from fractions import Fraction as F
import unittest

from .budget import Case, mass


class Budget(unittest.TestCase):
    def test_skip_observes_reserves(self):
        z = Case(4,1,1).row((4,8),1)
        self.assertGreater(z["skip"][0],max(z["oracle"]/2,z["twice"]))
        self.assertEqual(z["skip"][0],z["active"][0])

    def test_compare(self):
        for j in (2,6,8):
            for loop in (0,1):
                c = Case(j,1,loop)
                for a in ((7,1),(3,8),(8,8)):
                    z = c.row(a,1)
                    self.assertEqual(z["active"][0],z["skip"][0])
                    for n in (2,3):
                        v = c.row(a,n)
                        self.assertGreaterEqual(v["active"][0],v["available"][0])
                        self.assertLessEqual(v["active"][0],v["oracle"])

    def test_act(self):
        self.assertEqual(mass((1,8),1),0)
        self.assertGreater(mass((2,8),1),0)
        self.assertEqual(mass((2,8),2),0)
        self.assertEqual(Case(6,1,1).row((8,8),0)["active"][0],F(1))

    def test_deterministic(self):
        c = Case(0,1,False)
        for n in (2,3,4):
            z = c.row((6,7),n)
            self.assertEqual(z["active"][0],z["skip"][0])
