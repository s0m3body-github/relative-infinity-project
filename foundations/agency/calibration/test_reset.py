from fractions import Fraction as F
import unittest

from .reset import joint, claims, strategy, limit


class Reset(unittest.TestCase):
    def test_pair(self):
        full,life = (joint(mode,{}) for mode in ("full","life"))
        for table in (full,life):
            self.assertEqual(sum(sum(w) for w in table.values()),1)
            self.assertEqual(sum(max(w) for w in table.values()),F(1,2)+F(49,64)**2/4)
        self.assertEqual(sum(full["JJ"]),F(7203,131072))

    def test_program(self):
        for mode in ("hit","full","life"):
            result = strategy(18,mode,True)
            self.assertEqual(result["enabled"],[] if mode=="life" else ["JJ"])
            self.assertLessEqual(result["replay"],F(7,8)**20)
            self.assertEqual(result["value"]>F(7,8)**20,mode!="life")

    def test_limit(self):
        self.assertFalse(any(claims(17,k,"full") for k in range(1,17)))
        self.assertEqual([k for k in range(1,18) if claims(18,k,"full")],[3,4,5,6])
        self.assertEqual(limit(2,"life"),1+F(7,8)**2)
