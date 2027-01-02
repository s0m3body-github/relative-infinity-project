"""Reduced run of the grain study."""
import unittest
from foundations.agency.aspect.index import grain


class GrainTest(unittest.TestCase):
    def test_grain(self):
        grain.BURN,grain.EVENTS,grain.EARLY,grain.READ,grain.TRIALS = 16,(8,24),8,24,4
        out = grain.run("macaque71:0.6:1")
        self.assertEqual(out["nodes"],71)
        for size,bins in out["bins"].items():
            self.assertEqual(sum(b["events"] for b in bins.values()),2*4)
            for b in bins.values():
                self.assertLessEqual(b["after_512"],71*max(b["events"],1))
        total = lambda size:sum(b["after_512"] for b in out["bins"][size].values())
        self.assertGreater(total("all"),0)


if __name__=="__main__":
    unittest.main()
