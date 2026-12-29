from math import sqrt
from unittest import TestCase
from .budget import envelope,plan,frontier


class Budgets(TestCase):
    def test_limit(self):
        self.assertAlmostEqual(envelope(1.,0.,True),sqrt(8))
        self.assertAlmostEqual(envelope(.25,.25,False),2.)
        self.assertEqual(envelope(0.,0.,True),0)

    def test_minimum(self):
        self.assertIsNone(plan(.75,1,0.,0.,False))
        self.assertIsNotNone(plan(.9,1,0.,0.,True))
        self.assertIsNone(plan(.99,1,.05,0.,True))

    def test_extreme(self):
        for leak in (0.,.1,.5):
            self.assertLess(frontier(.82,leak,True),1e-10)
