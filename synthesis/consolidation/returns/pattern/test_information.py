"""Known minima, finite causal cones, receiver weights and signed synthetic signals."""
import unittest
import numpy as np
from . import information as info, packet_memory as s, weighting as w


class Information(unittest.TestCase):
    def test_exact_scalar(self):
        for y,n in (([0,2,4,6],2),([0,2.01,4.02],3),([2.4]*8,1)):
            a = info.cover(np.array(y)[:,None],1.)
            self.assertEqual(a["classes"],[n,n])
            self.assertEqual(a["bits"],[(n-1).bit_length()]*2)

    def test_joint(self):
        f = np.array([[0,0],[0,3],[3,0],[3,3]])
        self.assertEqual(info.cover(f[:,:1],1.)["bits"],[1,1])
        self.assertEqual(info.cover(f,1.)["bits"],[2,2])
        self.assertEqual(info.cover(f,1.5)["bits"],[0,0])
        self.assertEqual(info.cover(f,1.5,delta=.1)["classes"],[1,4])

    def test_harmonic(self):
        theta = np.arange(32)*np.pi/16
        y = 41.+4*np.cos(theta)+3*np.sin(theta)
        r = info.harmonic(y,2.)
        self.assertLess(r["residual"],1.e-10)
        self.assertEqual(r["classes"],3)
        self.assertEqual(r["bits"],2)

    def test_packet_matching(self):
        n = 16
        x = s.o.g.m.grid(n,55)
        z = s.prepare(x,n,3,7,7)
        np.testing.assert_allclose(z,s.o.start(x,n,12,7),atol=1.e-13)
        for k in (2,3,5):
            f = s.prepare(x,n,k,0,0)
            g = s.prepare(x,n,k,4,12)
            self.assertAlmostEqual(float(np.sum(abs(g)**2)/n),2.4)
            for law in ("linear","0","1"):
                a,b = f.copy(),g.copy()
                for key,val in s.o.fields(a,n,law).items():
                    np.testing.assert_allclose(val,s.o.fields(b,n,law)[key],atol=2.e-11)
                for y in (a,b):
                    s.o.advance(y,n,law,2*n,28*n+1)
                np.testing.assert_allclose(abs(a),abs(b),atol=2.e-12)

    def test_weighted_fit(self):
        t = np.arange(400,801)
        r = -.0037+.1066j
        a = np.array([.3+.2j,.11-.5j])
        b = r*w.m.partner(a)
        y = np.outer(np.exp(-.96513j*t),a)+np.outer(np.exp(.96513j*t),b)
        initial = w.m.tones(y,t,r)
        for window in (0,1,2):
            for lock in (True,False):
                ans = w.fit(y,t,r,initial,window,lock)
                self.assertAlmostEqual(ans["positive"],.96513,places=7)
                self.assertAlmostEqual(ans["negative"],-.96513,places=7)
                self.assertLess(ans["mismatch"],1.e-6)
        z = y.copy()
        z[0] += .2
        self.assertLess(w.fit(z,t,r,initial,1,False)["mismatch"],1.e-6)
        self.assertGreater(w.fit(z,t,r,initial,0,False)["mismatch"],1.e-4)
