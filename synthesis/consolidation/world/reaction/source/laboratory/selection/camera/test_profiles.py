import unittest
import numpy as np
from . import profiles as p


class Images(unittest.TestCase):
    def test_scales(self):
        for x,y in p.traces():
            self.assertTrue(len(x)>=40)
            self.assertTrue(-2.1<x.min()<-1.7)
            self.assertTrue(1.7<x.max()<2.1)
            self.assertTrue(np.all(np.diff(x)>0))
            self.assertGreater(y.max()-y.min(),52)
        self.assertAlmostEqual(p.spectrum()[1,0],0.)
        self.assertAlmostEqual(p.spectrum()[1,1],1.)

    def test_blur_conserves_integrated_signal(self):
        for shift in (-50,100):
            x = np.linspace(-6.,6.,4001)
            for b in (0.,.1,.4):
                width,period,contrast = p.apparent(.20,b,shift,-3.5)
                wt = np.exp(-.5*(x/width)**2)
                signal = wt@(contrast*np.cos(2*np.pi*x/period))/wt.sum()
                self.assertAlmostEqual(signal,p.C*np.exp(-.5*(.2*p.slope(shift,-3.5))**2),places=11)
        self.assertGreater(p.apparent(.20,.3,-50,0)[1],p.apparent(.20,0.,-50,0)[1])
        self.assertLess(p.apparent(.20,.3,-50,0)[2],p.C)

    def test_opposite_ports(self):
        x = np.linspace(-1.,1.,27)
        a,b = [p.image(x,0.,1.,0.,.6,1.5,.4,.7,s) for s in (-1,1)]
        np.testing.assert_allclose((a+b)/2,np.exp(-.5*(x/.6)**2))

    def test_round_trip_of_the_independent_profile(self):
        red = p.apparent(.20,.15,-50.,-3.5)
        recovered = p.infer(red)
        self.assertAlmostEqual(recovered["sigma"],.20)
        self.assertAlmostEqual(recovered["delay"],-3.5)
        self.assertAlmostEqual(recovered["blur"],.15)
        self.assertIsNone(p.infer((.65,1.5,.9)))

    def test_calibration_and_sign(self):
        for law in ("gauss","radial"):
            for f in (.35,.91):
                s = p.inverse(.4,f,law)
                self.assertAlmostEqual(p.fraction(-.4,s,law),f)
            self.assertLess(p.fraction(.4,4.,law),p.fraction(.2,4.,law))
        self.assertGreater(p.light()["constant_lower"],p.light()["constant_upper"])
