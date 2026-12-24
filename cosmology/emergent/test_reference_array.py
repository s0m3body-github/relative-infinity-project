"""Parity of the weak probe extension and sign controls for the distributed instrument."""
import unittest
import numpy as np
from . import reference_array as r


class Stations(unittest.TestCase):
    def test_existing_law(self):
        for mode in ("static","off","light"):
            a = r.p.launch("AB",mode,96,8,.01)
            z = r.p.launch("AB",mode,96,8,.01)
            r.p.e.q.step(a,8,7)
            r.evolve(z,8,7,np.ones(2))
            for key in ("z","h","v"):
                np.testing.assert_allclose(getattr(z,key),getattr(a,key),atol=2.e-13)

    def test_zero_weight(self):
        base = r.p.launch("AB","light",96,8,.01)
        z,w,sites = r.prepare("light",96,8,.6,0.)
        r.p.e.q.step(base,8,4)
        r.evolve(z,8,4,w)
        np.testing.assert_allclose(z.z[:2],base.z,atol=1.e-13)
        np.testing.assert_allclose(z.h,base.h,atol=1.e-13)
        self.assertEqual(len(sites),8)

    def test_uniform(self):
        t = np.arange(1001.)
        x = np.arange(8)*12
        clocks = [r.record(t,u+0*t,t) for u in x]
        data = r.links(clocks,7,0,96)
        for key,d in (("plus",96.),("minus",96.),("right",24.),("left",24.),
                      ("opposite",96.),("other",96.),("crossed",0.)):
            self.assertAlmostEqual(data[key],d)
        self.assertEqual(data["frequency"],1.)

    def test_drift(self):
        t = np.arange(1001.)
        clocks = [r.record(t,u+.1*t,t) for u in np.arange(8)*12]
        q = r.links(clocks,4,0,96)
        self.assertAlmostEqual(q["plus"],96/.9)
        self.assertAlmostEqual(q["minus"],96/1.1)
        self.assertLess(q["crossed"],0.)

    def test_lost(self):
        t = np.arange(1001.)
        clocks = [r.record(t,u+0*t,t) for u in np.arange(8)*12]
        clocks[1]=r.record(t[:10],np.ones(10)*12,t[:10])
        q = r.links(clocks,0,0,96)
        self.assertNotIn("right",q)
        self.assertIn("plus",q)
