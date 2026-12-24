"""Direct spatial averages and withheld strip controls."""
import unittest
import numpy as np
from . import flux as f


class SpatialSum(unittest.TestCase):
    def test_constant_envelope(self):
        x,w = f.rule(np.array([-1.,-.15,.6,1.]),20)
        self.assertAlmostEqual(sum(w),2.)
        self.assertAlmostEqual(w@x,0.)
        d = .27*np.cos(2*np.pi*x/1.5+.7)
        q = f.project(x,w,np.ones_like(x),d,1.5,1.,"signed")
        self.assertAlmostEqual(q["local"],.27)
        self.assertAlmostEqual(q["visibility"],.27*abs(np.sinc(2/1.5)))
        self.assertLess(q["held"],1.e-12)
        self.assertAlmostEqual(q["observed"],q["fitted"])

    def test_blue_origins(self):
        for j in (0,1):
            a,b,g = f.samples(j,"blue","blue")
            self.assertLess(max(a[0][0],b[0][0]),-1.75)
            self.assertGreater(min(a[0][-1],b[0][-1]),1.75)
            self.assertGreater(g,0.)

    def test_arbitrary_sum(self):
        x,w = f.rule(np.linspace(-1.,1.,22),12)
        s = 1+.17*x+.3*x*x
        d = .32*s*np.sin(2*np.pi*x/1.7)
        a = f.project(x,w,s,d,1.7,1.,"signed")
        b = f.project(x,w,s,-d,1.7,1.,"signed")
        self.assertAlmostEqual(a["visibility"],b["visibility"])
        self.assertAlmostEqual(a["observed"],-b["observed"])
        self.assertLessEqual(abs(a["fitted"]),a["visibility"])
        self.assertTrue(a["physical"])

    def test_zero_and_full_signal(self):
        self.assertEqual(f.extra(.2,.3),0.)
        self.assertAlmostEqual(f.extra(0.,.5),f.p.required(.05)/.5)
        self.assertIsNone(f.extra(.01,.02))
