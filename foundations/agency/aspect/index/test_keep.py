"""Reduced runs of the tenure study in states."""
import unittest
from foundations.agency.aspect.index import keep,tenure,engine,wired


class KeepTest(unittest.TestCase):
    def test_states(self):
        tenure.BURN,tenure.EVENTS,tenure.FIRST,tenure.READ,tenure.TRIALS = 16,(8,),4,16,4
        tune,diagram = engine.Net.tune,wired.diagram
        gains = {}
        for state in ("links:1.0","gain:0.5","links:0.5","forward:1.0"):
            out = keep.run(f"macaque71:{state}:1")
            gains[state] = out["mean_gain"]
            self.assertEqual(len(out["node_steps_held"]["128x8"]),4)
            self.assertIs(engine.Net.tune,tune)
            self.assertIs(wired.diagram,diagram)
        self.assertAlmostEqual(gains["gain:0.5"],.5*gains["links:1.0"],delta=.02*gains["links:1.0"])
        self.assertAlmostEqual(gains["links:0.5"],gains["links:1.0"],delta=.02*gains["links:1.0"])


if __name__=="__main__":
    unittest.main()
