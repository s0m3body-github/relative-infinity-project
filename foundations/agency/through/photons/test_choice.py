from unittest import TestCase
from math import isclose
from .choice import scales, nwatts, tally, limits, design, spectral


class Intervals(TestCase):
    def test_voltage(self):
        self.assertAlmostEqual(nwatts("S3",1.),10**1.12)
        self.assertAlmostEqual(nwatts("S5",0.),-.01601615)
        self.assertAlmostEqual(nwatts("S4",0.),-.1406973)
        self.assertEqual(scales("S1",0.,True),(0.,0.))
        for s in ["S1","S2","S3","S4","S5"]:
            a,b = scales(s,1.,False)
            self.assertTrue(b>a>0)
            self.assertTrue(isclose(a/b,spectral(),rel_tol=1e-12))

    def test_label(self):
        z = tally([(1,49),(1,49),(1,50),(2,50)])
        self.assertAlmostEqual(z["gap"],2/3)
        self.assertEqual(z["raw"],.75)
        self.assertAlmostEqual(z["balanced"],5/6)
        self.assertIsNone(tally([(1,49)])["gap"])
        self.assertEqual(tally([(1,49),(2,49)])["gap"],0.)
        with self.assertRaises(ValueError):
            tally([(1,51)])

    def test_budget(self):
        self.assertEqual(limits(1.,1,1,7),0.)
        self.assertGreater(limits(.9,200,200,200),.6)
        self.assertEqual(limits(-.9,200,200,200),limits(.9,200,200,200))
        self.assertIsNone(design(2,2,.1))
        self.assertEqual(design(2,2,0),[0.,0.,0.,0.])
        self.assertLess(design(12,0,.4)[0],design(3,0,.4)[0])
