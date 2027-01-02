"""Reduced runs of the trace and dwell studies."""
import unittest
from foundations.agency.aspect.index import trace,dwell


class TraceTest(unittest.TestCase):
    def test_trace(self):
        trace.BURN = 32
        out = trace.run("uncoupled:2.0:1")
        self.assertEqual(max(out["trace"]["units_differing"]),0.)
        out = trace.run("zero:8.0:1")
        self.assertEqual(len(out["trace"]["agreement"]),len(trace.MARKS))
        self.assertTrue(all(0<=v<=1 for v in out["trace"]["largest_overlap"]))

    def test_dwell(self):
        dwell.BURN,dwell.EVENTS,dwell.READ = 32,(16,40),32
        dwell.SPAN = dwell.EVENTS[-1]+dwell.READ+1
        out = dwell.run("2.0:4.0:1")
        self.assertEqual(sum(b["events"] for b in out["bins"]),2*dwell.TRIALS)
        self.assertTrue(0<=out["transitions_per_step"]<=1)


if __name__=="__main__":
    unittest.main()
