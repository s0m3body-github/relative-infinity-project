"""Reduced run of the cascade study."""
import unittest
from foundations.agency.aspect.index import cascade


class CascadeTest(unittest.TestCase):
    def test_reduced_run(self):
        cascade.BURN,cascade.EVENTS,cascade.RESET,cascade.READ = 32,(16,40),8,32
        out = cascade.run("1.0:16:3.5:1")
        self.assertEqual(sum(b["events"] for b in out["bins"].values()),2*cascade.TRIALS)
        for b in out["bins"].values():
            self.assertLessEqual(b["kept"],16*max(b["events"],1))


if __name__=="__main__":
    unittest.main()
