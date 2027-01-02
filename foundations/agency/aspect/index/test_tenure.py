"""Reduced run of the tenure study."""
import unittest
from foundations.agency.aspect.index import tenure


class TenureTest(unittest.TestCase):
    def test_tenure(self):
        tenure.BURN,tenure.EVENTS,tenure.FIRST,tenure.READ,tenure.TRIALS = 16,(8,24),4,24,4
        out = tenure.run("macaque71:0.9:1")
        for size in tenure.SIZES:
            first,held,late = (out[q][size] for q in ("decided_after_64","node_steps_held","decided_after_1024"))
            self.assertEqual(len(first),2*4)
            for d,h in zip(first,held):
                self.assertLessEqual(h,d*(24-4+1))
                self.assertGreaterEqual(h,d if d else 0)
        self.assertGreater(sum(out["decided_after_64"]["all"]),0)


if __name__=="__main__":
    unittest.main()
