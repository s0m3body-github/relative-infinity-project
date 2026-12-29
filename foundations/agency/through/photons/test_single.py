from unittest import TestCase
from math import exp,log
from .single import switched,one


class Ceiling(TestCase):
    def test_exact(self):
        for a in (.01,.3,1.,2.,5.,8.):
            self.assertAlmostEqual(one(a,0),1-exp(-a))
            self.assertAlmostEqual(switched(a,0),one(a,0))
            self.assertEqual(one(a,a),0.)
            for b in (a/8,a/3,a*.9):
                self.assertLessEqual(one(a,b),switched(a,b)+1e-12)

    def test_known(self):
        self.assertAlmostEqual(one(2*log(2),log(2)),.25)
