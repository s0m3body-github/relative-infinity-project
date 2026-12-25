"""Time reversal, signed energy, interception and continuous alignment."""
import unittest
import numpy as np
from . import hold as h


class Hold(unittest.TestCase):
    def test_uninterrupted(self):
        x = np.array([0.,h.w,-h.w,2*np.pi])
        v = np.array([2*np.pi/h.T,-2*h.w/h.T,-1.e-6,0.])
        np.testing.assert_array_equal(h.aligned(x,v),[False,True,False,True])

    def test_inverse(self):
        s = np.linspace(-1,1,65)
        x = h.w*np.concatenate((s,s,np.ones_like(s),-np.ones_like(s)))
        y = h.w*np.concatenate((np.ones_like(s),-np.ones_like(s),s,s))
        v = (y-x)/h.T
        a,b,_,_ = h.timed(x,v,"rk",32,back=True)
        self.assertLess(abs(a).max(),h.D)
        self.assertLess(abs(b).max(),h.V)
        c,d,work,err = h.timed(a,b,"rk",32)
        np.testing.assert_allclose(c,x,atol=2e-11)
        np.testing.assert_allclose(d,v,atol=2e-11)
        self.assertLess(abs(work-(d*d-b*b)/2).max(),1.e-11)
        self.assertLess(err,1.e-11)

    def test_recoil(self):
        x = np.array([.1,.4,.7])
        v = np.array([.002,.01,-.004])
        E = np.full_like(x,4.)
        q,z,J,duration,status,err,peak = h.moving(x,v,E,4.,"rk",32)
        self.assertTrue(np.all(status==0))
        self.assertTrue(np.all(duration>42.))
        self.assertLess(err,1.e-10)
        np.testing.assert_allclose(J+z*z/2,E+v*v/2,atol=1.e-10,rtol=0.)
        self.assertGreater(abs(J-E).max(),1.e-6)
        self.assertTrue(np.isfinite(peak))
        self.assertFalse(np.allclose(x,q))

    def test_barrier(self):
        x = np.array([np.pi])
        _,z,J,_,status,_,_ = h.moving(x,x*0,x*0+.03,.03,"rk",32)
        self.assertEqual(status[0],1)
        self.assertEqual(z[0],0.)
        self.assertAlmostEqual(J[0],.03)

    def test_equal_common_angle(self):
        phi,psi = np.array([.8,-1.]),np.array([.5,-1.2])
        for angle in (0,np.pi):
            x = (phi+angle)-(psi+angle)
            q,z,_,_ = h.timed(x,x*0,"verlet",64)
            if angle:
                np.testing.assert_allclose(q,y,atol=1.e-13)
                np.testing.assert_allclose(z,v,atol=1.e-13)
            y,v = q,z

    def test_exact_pulses(self):
        self.assertEqual(h.HEIGHTS["H"],(4/21,11/21))
        x = np.array([np.pi])
        q,v,work,_ = h.timed(x,x*0,"rk",32)
        np.testing.assert_allclose(q,x,atol=1.e-13)
        self.assertLess(abs(v).max(),1.e-13)
        self.assertFalse(h.aligned(q,v)[0])
        self.assertAlmostEqual(work[0],0.)

    def test_area_work_bound(self):
        target = h.targets()
        self.assertAlmostEqual(target["immediate"],.40625)
        self.assertAlmostEqual(target["optimum"],2/3)
        self.assertAlmostEqual(target["timed_floor"],37/288*(h.w/h.T)**2)
        self.assertGreater(target["cylinder_floor"],target["timed_floor"])
