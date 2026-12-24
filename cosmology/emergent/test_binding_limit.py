"""Keep a zero-load reference and demand agreement across both derivative paths."""
import unittest
from . import binding_limit as s


class Limit(unittest.TestCase):
    def test_equal_scale_zero_load(self):
        for b in (-.004,.004):
            w = s.frequencies(128,0.,b,1.e-8)
            self.assertAlmostEqual(w[1]/w[0],s.np.cos(.85)/s.np.cos(.60),places=9)

    def test_primary_energy(self):
        val = s.terms((.60,),128,.5,96,1.e-9)
        self.assertAlmostEqual(val["D"],.019345156084,delta=1.e-8)
        self.assertLess(abs(val["closure"]),1.e-7)

    def test_disagreeing_signs_cannot_pass(self):
        self.assertEqual(s.decision([1.e-9,-1.e-9],1.e-13),0)
        self.assertEqual(s.decision([1.e-9,1.1e-9],1.e-13),1)
        self.assertEqual(s.decision([-1.e-9,-1.1e-9],1.e-13),-1)
        self.assertEqual(s.decision([1.e-9,1.1e-9],3.e-10),0)
