from fractions import Fraction as F
from unittest import TestCase
from .chebyshev import coefficients, construction, error_budget


class MissingMass(TestCase):
    def test_degree_one(self):
        for a in (F(1,2),F(1,8)):
            vector,eps = coefficients(a,1)
            self.assertEqual(vector,[2/(1+a)])
            self.assertEqual(eps,(1-a)/(1+a))

    def test_endpoint_pair(self):
        z,plus,minus = construction(.25,3)
        self.assertAlmostEqual(sum(plus),1)
        for k in range(1,4):
            self.assertAlmostEqual(sum(v*x**k for v,x in zip(plus,z)),
                                   sum(v*x**k for v,x in zip(minus,z)))
        _,target = coefficients(F(1,4),3)
        self.assertAlmostEqual((1-sum(minus))/(1+sum(minus)),float(target))

    def test_more_is_not_always_better(self):
        self.assertGreater(error_budget(F(1,4),12,F(1,1000)),
                           error_budget(F(1,4),3,F(1,1000)))
