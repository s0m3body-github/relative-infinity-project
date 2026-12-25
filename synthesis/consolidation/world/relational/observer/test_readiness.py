import unittest

from . import readiness as r


class Timing(unittest.TestCase):
    def test_free_and_reciprocal(self):
        for m in (0, r.U//2, 2*r.U):
            lo,hi = r.duration((m,m))
            self.assertLessEqual(lo,hi)
            if not m:
                self.assertLessEqual(lo,2*r.U)
                self.assertGreaterEqual(hi,2*r.U)
        with self.assertRaises(ValueError):
            r.duration((r.U,r.U))

    def test_neighbours(self):
        for j in (3,108,352):
            row = r.station(j)
            self.assertFalse(row["flags"])
            self.assertLess(row["pass"][1],r.U)
            self.assertGreater(row["turn"][0],r.U)

    def test_last_cut(self):
        self.assertFalse(r.final()["flags"])
        self.assertLess(r.loss(2*r.U)[0],1000)
