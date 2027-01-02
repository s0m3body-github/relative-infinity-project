"""Reduced runs of the state study on measured wiring."""
import unittest
from foundations.agency.aspect.index import depth,engine,wired
import numpy as np


class DepthTest(unittest.TestCase):
    def setUp(self):
        depth.BURN,depth.EVENTS,depth.READ,depth.TRIALS = 16,(8,16),16,4

    def test_states(self):
        for state,factor in (("links","0.5"),("gain","0.5")):
            out = depth.run(f"macaque71:{state}:{factor}:1")
            self.assertEqual(out["nodes"],71)
            for v in out["decided"].values():
                self.assertEqual(len(v),2*4)

    def test_forward_has_no_closed_path(self):
        out = depth.run("macaque71:forward:1.0:1")
        count,links,kinds = wired.diagram("macaque71")
        rank = np.random.default_rng([20276000,1,depth.DIAGRAMS.index("macaque71")]).permutation(count)
        kept = [(t,s) for t,s,w in links if rank[s]<rank[t]]
        self.assertEqual(out["links"],len(kept))
        drives,closed = engine.on_closed_path(count,kept)
        self.assertEqual(int(closed.sum()),0)


if __name__=="__main__":
    unittest.main()
