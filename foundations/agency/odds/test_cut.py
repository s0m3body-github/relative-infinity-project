from fractions import Fraction as F
import unittest

from .cut import compare_cut


class TwoSlots(unittest.TestCase):
    def test_return(self):
        for trusted in (False,True):
            x = compare_cut((7,1),False,trusted)
            self.assertGreater(x["one"],x["full"])
            self.assertEqual(x["blank"],x["one"])
            self.assertEqual(x["full"], F(6665081,1677721600) if trusted else F(9893745,4966055936))

    def test_no_initial_funding(self):
        z = compare_cut((1,1),True,False)
        self.assertEqual(z["blank"],z["full"])
