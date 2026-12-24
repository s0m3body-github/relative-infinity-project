"""Motionless equilibrium, free launch and signed factorial measurements."""
import unittest
import numpy as np
from . import zero_echo as e


class Echo(unittest.TestCase):
    def test_isolated_bvp(self):
        for pair in ("AB","AC"):
            a = e.equilibrium(pair,48,24,"one")
            b = e.z.prepare(pair,"rest",48,24,"one")
            np.testing.assert_allclose(a[0],b[0],atol=2.e-8,rtol=0.)
            np.testing.assert_allclose(a[1],b[1],atol=2.e-9,rtol=0.)

    def test_antipode(self):
        z,f,v,g,w,c = e.equilibrium("far",96,24,"one")
        np.testing.assert_allclose(np.sum(abs(z)**2,axis=(1,2))/24,
                                   4*np.array(e.z.TYPES["far"]),atol=1.e-7)
        self.assertEqual(int(np.argmax(abs(z[2,0]))),0)

    def test_difference(self):
        a,b,c,d = [np.array([j,-j]) for j in (1,3,7,10)]
        self.assertTrue(np.all(e.factor([a,b,c,d])["interaction"]==[1,-1]))
        self.assertTrue(np.all(e.factor([a,b,c,d])["matter"]==[2,-2]))

    def test_echo(self):
        t = np.arange(1201)/4
        s = e.measure(np.array([.78*t,.71*t]),t,96)
        self.assertAlmostEqual(s["growth"],0.,places=12)
        self.assertAlmostEqual(s["late"],0.,places=12)
        self.assertAlmostEqual(s["line"],0.,places=12)
