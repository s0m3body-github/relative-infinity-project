"""Reduced run of the ignition study."""
import unittest
from foundations.agency.aspect.index import ignite


class IgniteTest(unittest.TestCase):
    def test_ignite(self):
        ignite.BURN,ignite.EVENTS,ignite.MARKS,ignite.READ,ignite.TRIALS = 16,(8,24),(4,24),24,4
        out = ignite.run("macaque71:0.6:1")
        self.assertEqual(out["nodes"],71)
        for size,marks in out["decided"].items():
            self.assertEqual(sorted(marks),["24","4"])
            for v in marks.values():
                self.assertEqual(len(v),2*4)
                self.assertTrue(all(0<=q<=71 for q in v))
        self.assertGreater(sum(out["decided"]["all"]["24"]),0)


if __name__=="__main__":
    unittest.main()
