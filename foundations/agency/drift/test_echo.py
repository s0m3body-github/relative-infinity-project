from fractions import Fraction as F
import unittest

from .echo import comparison, cap_raw, cap_votes, prediction


class Echo(unittest.TestCase):
    def test_return(self):
        for j in (2,4,6,7,8):
            self.assertEqual(comparison(j,0)[9]["best"], F(1,2))
            self.assertEqual(cap_raw(j,8,2),cap_votes(j,8,2))
            self.assertEqual(cap_raw(j,2,1), (1+F(j,8)**2)/2)
        self.assertEqual(cap_raw(6,5,5),F(463,512))
        self.assertEqual(cap_raw(6,5,1),F(863,1024))

    def test_wrong_prior(self):
        for j in (2,6,7):
            self.assertLess(prediction(j,1)[1],F(1,2))
            self.assertEqual(prediction(j,73)[0]+prediction(j,73)[1],1)
        self.assertEqual(prediction(8,3),(1,0))
