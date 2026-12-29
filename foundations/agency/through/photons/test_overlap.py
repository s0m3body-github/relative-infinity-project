from unittest import TestCase
from math import exp, log
from .overlap import entropy, count_curve, envelope, lower, at, frontier, point


class Trade(TestCase):
    def test_equal_gap(self):
        from .limit_study import ratio
        self.assertNotEqual(point(.4,.3)[0],point(.1,0)[0])
        a = ratio(4,3,10)
        b = ratio(1,0,10)
        self.assertEqual(a[0],b[0])
        for i in (0,1):
            self.assertEqual(envelope([(0,0,0),a,b],i)[-1][1],b[1+i])

    def test_dark(self):
        for mu in (.1, log(2), 3., 10.):
            p = 1-exp(-mu)
            f = count_curve(mu,0)
            self.assertAlmostEqual(f[-1][0],p)
            for weight in (.25, .75, 1):
                d = weight*p
                self.assertAlmostEqual(at(envelope(f,0),d),weight*entropy(p)/2)
                self.assertAlmostEqual(at(envelope(f,1),d),weight*p*(1-p))

    def test_boundaries(self):
        self.assertEqual(lower(0.,0.),(0.,0.))
        self.assertEqual(lower(.8,1.),(0.,0.))
        with self.assertRaises(ValueError):
            lower(.6,.5)
        with self.assertRaises(ValueError):
            count_curve(1,2)
        with self.assertRaises(ValueError):
            at([(0.,0.),(.25,.1)],.5)
        self.assertEqual(frontier([(.2,.3),(0,0),(.1,.2),(.2,.2)]),[(0,0),(.2,.2)])

    def test_positive_floor(self):
        f = count_curve(3,2)
        for k in (0,1):
            bound = at(envelope(f,k),.1)
            self.assertGreaterEqual(bound,lower(.1,f[-1][0])[k])
            self.assertGreater(bound,0)
        self.assertEqual(count_curve(2.,2.),[(0,0,0)])
