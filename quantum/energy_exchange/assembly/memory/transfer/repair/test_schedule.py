"""Only encounters clock a decision. Cost every output, even an empty syndrome."""
import unittest
from . import schedule as s


class Schedule(unittest.TestCase):
    def test_mask(self):
        for start in (0, 1):
            self.assertEqual(s.cuts(start, 0), [start, 12])
            self.assertEqual(s.cuts(start, 2), [start, start+2, 12])
            m = (1 << (11-start))-1
            self.assertEqual(s.cuts(start, m), list(range(start, 13)))
            self.assertEqual(s.local(start, m), 24*(11-start)+(3 if start else 6))

    def test_increments(self):
        self.assertEqual(s.SIZES, [7, 5, 5, 9])

    def test_one(self):
        test = dict(m=1, den=4, coeff={"3": 7, "7": -3}, marginals=[1], common=1)
        n, d = 3, 5
        v, naive = s.value(test, 1, n, d)
        self.assertAlmostEqual(v/s.unit(d), (7*.6**3-3*.6**7)/4)
        self.assertAlmostEqual(v/s.unit(d), naive)
