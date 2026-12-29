from fractions import Fraction as F
import unittest

from .table import install, example


class Instrument(unittest.TestCase):
    def test_numeric_order(self):
        from .table_study import largest
        rows = {"100333":install("1003","33"),"101741":install("1017","41")}
        self.assertEqual(largest(rows),(F(9,25600),"101741"))

    def test_guard(self):
        from .guard import protect
        for k,r in (("1007","12"),("1017","12"),("1002","41")):
            g = protect(k,r,install(k,r))
            self.assertTrue(g["protected"])
            self.assertGreater(g["full"],0)
            self.assertLess(g["adverse"],0)

    def test_primary(self):
        z = install("1002","41",True)
        self.assertEqual(z["loss"], F(81,18944))
        self.assertGreater(z["change"],0)
        self.assertEqual(z["cut"], F(1,4))
        self.assertTrue(z["programs"])

    def test_routine(self):
        for k in ("1007","1017"):
            z = install(k,"12",True)
            self.assertTrue(z["more"])
            self.assertGreater(z["change"],0)
        self.assertTrue(example())
