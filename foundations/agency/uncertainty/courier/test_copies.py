from fractions import Fraction as F
import unittest
from . import copies as c


class Duplication(unittest.TestCase):
    def test_inverted_return(self):
        trial = c.follow(-140,F(45,56),"+Z")
        self.assertEqual(trial["where"]["12"]["0"],["-XIIII"])
        self.assertAlmostEqual(trial["bell"],0.)
        self.assertFalse(trial["flags"])

    def test_equal_support(self):
        state = c.visible([(1,"XXIII"),(-1,"ZZIII")],"+Y")
        self.assertEqual(state,{"01":["+XXIII","-ZZIII"]})

    def test_examples(self):
        for v,x,m in ((-140,F(45,56),"-Z"),(-880,F(31,224),"-Y")):
            result = c.follow(v,x,m)
            self.assertFalse(result["flags"])
            self.assertIn("0",result["where"]["12"])
            self.assertIn("4",result["where"]["12"])
            self.assertAlmostEqual(result["bell"],.5)
            if v==-880:
                self.assertIn("1",result["where"]["11"])

    def test_unpolarized(self):
        result = c.follow(4,F(151,224),"+I")
        self.assertEqual(list(result["where"]["6"]),["4"])
