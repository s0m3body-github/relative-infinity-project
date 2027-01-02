"""Reduced runs of the extent and consistency studies."""
import unittest
from foundations.agency.aspect.index import extent,consistent


class ExtentTest(unittest.TestCase):
    def test_extent(self):
        extent.BURN,extent.EVENTS,extent.READ = 32,(16,40),32
        for part in ("extra:16:4.0:3.5:1","ring:8:12.0:20.0:1"):
            out = extent.run(part)
            self.assertEqual(sum(b["events"] for b in out["bins"]),2*48)
        self.assertEqual(len(extent.wiring("extra",16,__import__("numpy").random.default_rng(1))),32)

    def test_consistent(self):
        consistent.BURN,consistent.AFTER = 32,32
        out = consistent.run("aligned:0.1:4.0:1")
        self.assertTrue(all(0<=out[k]<=1 for k in ("ring_links_satisfied","free_side_at_last_silent_step","silenced_side_restored")))


if __name__=="__main__":
    unittest.main()
