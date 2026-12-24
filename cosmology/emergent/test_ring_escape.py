"""A circulation, a restoring release and a long clock with fixed reflectors."""
import unittest
import numpy as np
from . import ring_escape as e


class Excursions(unittest.TestCase):
    def test_return(self):
        y = [20.,20.2,21.,20.8,20.,19.,2.,-.8,-1.2,0.,1.1]
        q = e.outcome(np.arange(len(y)),np.array(y),96,20)
        self.assertEqual(q["event"],"return")
        self.assertEqual(q["peak"],[2.,21.])
        self.assertEqual(q["back"],5)
        self.assertEqual(q["passages"],[8,10])
        self.assertEqual(q["images"],[])

    def test_lap(self):
        t = np.arange(120.)
        q = e.outcome(t,20+t,96,20)
        self.assertEqual(q["event"],"radius")
        self.assertEqual(q["lap"],96.)
        self.assertEqual(q["opposite"],28.)
        self.assertEqual(q["passages"],[])
        self.assertEqual(q["images"],[[28.,1]])

    def test_horizon(self):
        t = np.arange(100.)
        self.assertEqual(e.outcome(t,20+.1*t,192,20)["event"],"unresolved")
        self.assertEqual(e.outcome(t,20-.1*t,192,20)["event"],"inward")

    def test_monotonic_bracket_only(self):
        self.assertIsNone(e.bracket(["return","radius","return"]))
        self.assertIsNone(e.bracket(["return","unresolved","radius"]))
        self.assertIsNone(e.bracket(["return","return","return"]))
        self.assertEqual(e.bracket(["return","return","radius"]),[.01,.015])

    def test_range(self):
        for L in (96,144,192):
            t = np.arange(4609)/4
            z = np.exp(-.6j*t)
            rows = list(zip(t,t*0,t*0+20,z,z))
            p = e.detector(rows,L,20,.6)
            self.assertAlmostEqual(p["net"],0.)
            self.assertAlmostEqual(p["max_radar"],20.)
            self.assertIsNone(p["radar40"])

    def test_charge_across_edge(self):
        L,n = 144,8
        x = e.grid(L,n)
        z = np.exp(-((x-71.75+72)%144-72)**2)
        r = e.centre(np.stack((z,z)),n,np.exp(2j*np.pi*x/L),-72.,L)
        self.assertAlmostEqual(r[0],-72.25,8)
        self.assertGreater(r[2],.99)

    def test_bigger_rings(self):
        small,_ = e.launch("AB",20,96,8,.01,"light")
        big,_ = e.launch("AB",20,192,8,.01,"light")
        s = 48*8
        for a,b in ((small.z,big.z),(small.h,big.h),(small.v,big.v)):
            np.testing.assert_allclose(a[...,s-64:s+64],b[...,2*s-64:2*s+64],atol=2.e-8)

    def test_cut(self):
        state,_ = e.launch("AA",20,96,8,0.,"static")
        f = e.flux(state,8,20)
        np.testing.assert_allclose(f,0.,atol=2.e-10)
