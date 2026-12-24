"""Bounds must work across contact edges and for signed curvatures."""
import unittest
import numpy as np
from . import bound as b


class Shells(unittest.TestCase):
    def test_signed_lens(self):
        r = np.array([.032,.04,.05,.1])
        R = .0285
        w = np.array([1.,-.7,-.6,.89])
        v = .01*w[::-1]
        edges = np.arange(161)*.001
        upper = b.enclose(r,w,v,R,edges)
        for k,x in enumerate(edges[:-1]):
            for radius in (x,x+.0002,x+.0007,x+.001):
                f,g = b.tu.lens(r,R,radius)
                self.assertLessEqual(w@f+v@g,upper[k]+1.e-10)

    def test_tilted(self):
        for i in range(2):
            for mode in ("full","bare","level","swing"):
                edges = np.arange(161)*.001
                x,q = b.instrument(i,4,mode,edges)
                y = b.tu.simulate(i,4,mode,edges)
                self.assertAlmostEqual(x/y[0],1.,places=9)
                self.assertTrue(np.all(q>=np.maximum(y[:-1],y[1:])-1.e-6))
                self.assertLess(b.support(i),.16)

    def test_known_bad_history(self):
        self.assertLess(b.m.D["results"]["incoming"]["phase"][21],.340)
        self.assertGreater(b.m.D["results"]["corrected"]["phase"][21],.35)

    def test_all_dates(self):
        q = b.cuts("II")
        self.assertEqual(len(q["all"]),21)
        self.assertAlmostEqual(q["original"]["contrast"],1.672450652,places=8)
        self.assertEqual(q["original"]["n"],7)
