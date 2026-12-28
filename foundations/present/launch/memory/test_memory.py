import unittest

import numpy as np
from .measure import trial
from .decision import features, rotate, interpolate, distances


class MemoryTest(unittest.TestCase):
    def test_equal_input(self):
        r=trial(8,448,8,"reset")
        self.assertEqual(r["states"][0],r["states"][1])
        self.assertFalse(r["flags"])

    def test_loading(self):
        r=trial(8,448,8,"normal")
        self.assertTrue(all(x["energy"]>0 for x in r["states"]))
        self.assertGreater(r["states"][1]["disturbance"],1e-8)
        self.assertGreater(max(abs(a-b) for a,b in zip(*[x["release"] for x in r["states"]])),1e-6)
        for t in r["states"]:
            self.assertLess(t["drift"][1],1e-9)
            self.assertLess(t["drift"][2],.005)
        no=trial(8,448,8,"omit")
        self.assertEqual(no["states"][0]["disturbance"],0.)

    def test_invariant(self):
        x=np.array([list(range(16)),[0]*16],dtype=float)
        self.assertLess(np.max(abs(features(x,"both")-features(rotate(x,8.5),"both"))),1e-10)
        self.assertGreater(np.max(abs(features(x,"both")-features(-x,"both"))),.01)

    def test_nodes_and_ties(self):
        x=np.arange(17,dtype=float)[:,None]**3
        self.assertTrue(np.all(interpolate(x)[::64]==x))
        self.assertAlmostEqual(interpolate(x)[96,0],1.5**3)
        d=distances(np.array([[0.,2.],[0.,0.]]),np.array([[0.,1.]]))
        self.assertEqual(d.tolist(),[1.])
