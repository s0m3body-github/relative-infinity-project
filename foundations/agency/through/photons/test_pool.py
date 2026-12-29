from unittest import TestCase
from math import exp
from .pool import allocate, bound, observed
from .overlap import at,bounds


class Blocks(TestCase):
    def test_fill(self):
        for d in (0., .1, .2, .5):
            g = bounds(4.,2.)[0]
            self.assertAlmostEqual(allocate([(1.,g)],d,0.),at(g,d))
        curves = [(.5, [(0.,0.),(.25,.125)]), (.5, [(0.,0.),(.75,.075)])]
        self.assertAlmostEqual(allocate(curves,.375,0),.0375)
        self.assertAlmostEqual(allocate(curves,.5,0),.1)
        self.assertIsNone(allocate(curves,.51,0))
        self.assertAlmostEqual(allocate(curves,.6,.2),.08)
        self.assertEqual(allocate(curves,.5,1.),0)

    def test_files(self):
        a,b = bound([1.]*16,.01)
        self.assertAlmostEqual(b,(1.75*exp(-4.605170185988091/16)-1)/.75)
        self.assertTrue(0<a<b<1)
        self.assertEqual(bound([], .01),(0.,0.))
        for x in (-1.,0.):
            self.assertEqual(bound([x]*15,.01),(0.,0.))

    def test_adverse(self):
        self.assertEqual(observed([(1,49),(2,50)]),1.)
        self.assertEqual(observed([(1,49),(2,0)]),0.)
        self.assertEqual(observed([(1,0),(2,50)]),0.)
        self.assertEqual(observed([(1,49)]),-1.)
        self.assertEqual(observed([(1,50),(2,49)]),-1.)
