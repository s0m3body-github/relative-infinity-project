"""Cross term, the uniform-field null and the finite harmonic transfer."""
import unittest
import numpy as np
from . import bias as b, common as c


class Bias(unittest.TestCase):
    def test_both_fields(self):
        for d in (-.1,.1):
            self.assertAlmostEqual(b.effect(41.,d),b.UNIT*((41+d)**2-41**2))
            self.assertAlmostEqual(b.effect(0.,d),b.effect(0.,-d))
        self.assertAlmostEqual(b.effect(41.,.1)/b.effect(0.,.1),821.)

    def test_uniform(self):
        for setup in b.HISTORY:
            a = b.arcs(setup,5,1)
            self.assertAlmostEqual(b.dwell(a,-20.,20.),0.,places=12)
            self.assertEqual(b.fourier(a,np.array([0.]))[0],0.)
            # Direct quadrature in time compared to the exact oscillatory integral.
            z,w = b.nodes(a,180)
            k = np.array([.1,2.,12.,44.])
            np.testing.assert_allclose(b.fourier(a,k),np.exp(1j*np.outer(k,z))@w,atol=2.e-10)
            self.assertAlmostEqual(float(z@w),0.,places=10)

    def test_duration(self):
        g = c.p.GRAVITY
        x = np.array([[0.,-.5,.5,1.]])
        self.assertAlmostEqual(b.dwell(x,-.01,.1),2*np.sqrt(2*.01/g))
        self.assertEqual(b.dwell(x,.1,.2),0.)

    def test_filter(self):
        a = b.arcs("base",5,1)
        p = b.cylinder(a,.058,"low")
        q = b.cylinder(a,.058,"fine")
        self.assertLess(abs(p["grid"]-q["grid"]),1.e-6)
        self.assertGreaterEqual(p["upper"],q["grid"]-1.e-8)
        self.assertLess(q["upper"],8*c.p.T)

    def test_field(self):
        z = np.array([-.1,0.,.1])
        a = b.field(z,"low")
        np.testing.assert_allclose(np.trace(a,axis1=1,axis2=2),0.,atol=1.e-9)
        np.testing.assert_allclose(a[0].diagonal(),a[2].diagonal(),atol=1.e-10)
        self.assertAlmostEqual(a[0,0,2],-a[2,0,2])
        np.testing.assert_allclose(a,b.field(z,"fine"),atol=1.e-6)

    def test_signed_windows(self):
        a = np.zeros_like(c.BASE)
        self.assertEqual(b.allowed(c.BASE,a,a,c.PRIORITY),[])
        valid = b.allowed(c.REFERENCE,a,a,np.ones(24,dtype=bool))
        self.assertEqual(valid,[])
        test = np.zeros(24,dtype=bool)
        test[21] = True
        a[5,1] = -.1
        windows = b.allowed(c.BASE,a,a*0,test)
        self.assertTrue(.16<windows[0][0]<.17)
        self.assertEqual(windows[0][1],1.)
