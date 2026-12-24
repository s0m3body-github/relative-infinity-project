"""Spatial readout must preserve norm, arrival position, fringe swing and optical limits."""
import unittest
import numpy as np
from . import packet as x, reentry as r


class Packet(unittest.TestCase):
    def test_motion(self):
        size = 16384
        v,step = x.grid(size,3.5,.23)
        z = np.arange(-size//2,size//2)*step
        amp = np.exp(-.25*(v/.2)**2)
        y = x.free(v,1.25)*amp
        y = abs(x.image(y,size//2))**2
        y /= y.sum()
        self.assertAlmostEqual(float(y@z),1.25,places=7)
        expected = np.hypot(.2*x.TE,x.R/(2*.2))
        self.assertAlmostEqual(float(np.sqrt(y@((z-1.25)**2))),expected,places=7)

    def test_analyzer(self):
        rng = np.random.default_rng(8153)
        size = 4096
        a,b = rng.normal(size=(2,size))+1j*rng.normal(size=(2,size))
        h,k = np.cos(a.real),np.sin(a.real)*np.exp(1j*b.real)
        slow = x.image(h*a,size//2),x.image(-k.conj()*b,size//2)
        fast = x.image(k*a,size//2),x.image(h.conj()*b,size//2)
        def totals(paths):
            return np.array([v.sum() for v in x.moments(*paths)])
        l,u = totals(slow),totals(fast)
        self.assertAlmostEqual(float((l+u)[0].real),float((abs(a)**2+abs(b)**2).sum()),places=8)
        self.assertLess(abs((l+u)[1]),1.e-9)
        self.assertLess(abs(l[1]+2*np.sum(h*k*a*b.conj())),1.e-9)

    def test_detector(self):
        phi = np.linspace(0,2*np.pi,10001)
        a,b,d,e = .4,.26+.1j,.6,-.13+.2j
        z = np.exp(1j*phi)
        ratio = (a+(b*z).real)/(a+d+((b+e)*z).real)
        self.assertAlmostEqual(x.swing(a,b,d,e),np.ptp(ratio),places=6)
        self.assertAlmostEqual(x.swing(.5,.4j,.5,-.4j),.8)
        self.assertAlmostEqual(x.swing(.6,.0,.3,.0),0.)

    def test_delays(self):
        v = np.linspace(-1,1,29)
        omega = v*r.p.K*.001
        # Every production branch carries a complex probability amplitude.
        seq = [v+1j,v*1j,np.ones_like(v,dtype=complex)]
        for t in (0.,-13.e-6,7.e-6):
            expected = sum(a*np.exp(-1j*omega*(j+1)*t) for j,a in enumerate(seq))
            np.testing.assert_allclose(x.arrival(seq,np.exp(-1j*omega*t)),expected)
        t = np.linspace(-4,4,33)
        s = np.exp(-t*t/2)
        self.assertAlmostEqual(x.width(t,s),1.)
        self.assertIsNone(x.width(t,np.ones_like(t)))

    def test_equal_arms(self):
        # Cover the full ±13 mm integration window without wrapping.
        size = 32768
        v,dz = x.grid(size,2.,.19)
        a = np.exp(-.25*(v/.08)**2)*x.free(v,0.)/np.sqrt(2)
        h = np.full_like(a,1/np.sqrt(2))
        y = x.camera(np.array([h,-1j*h,a,a]),dz,np.zeros(1),2*np.sum(abs(a)**2))
        for r0 in y.values():
            self.assertAlmostEqual(r0["fraction"],.5,places=7)
            self.assertLess(r0["modulation"],1.e-6)
            self.assertGreater(r0["contrast"],.9999)
