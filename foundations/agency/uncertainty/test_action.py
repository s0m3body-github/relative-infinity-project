from unittest import TestCase
from fractions import Fraction as F
from . import action as a


class Sensitivity(TestCase):
    def test_best(self):
        best = a.collision(a.fast(12),12)
        self.assertEqual(best[:5],[F(1),F(1),F(1,2),F(3,8),F(7,32)])
        self.assertEqual(a.collision(0,12),[F(1)]*13)
        for t in range(11):
            self.assertEqual(4*best[t+2],best[t+1]+best[t])

    def test_region(self):
        for n in range(1,10):
            meet = a.collision(a.fast(12),12)
            profile = a.spectrum(n,meet)
            self.assertEqual(sum(profile),1)
            p = F(1)
            for x in range(n):
                p *= meet[1+min(x,n-1-x)]
            self.assertEqual(profile[0],p)
            self.assertEqual(a.spectrum(n,[F(1)]*13)[0],1)
