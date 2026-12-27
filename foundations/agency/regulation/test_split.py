"""An unread half, an accessible joint record and a severed causal path."""
import unittest
from fractions import Fraction as F
from . import split as s


class Access(unittest.TestCase):
    def test_arrival(self):
        for value in (0, 1):
            self.assertIsNone(s.receive(value, 3, 2))
            self.assertEqual(value, s.receive(value, 3, 4))
            self.assertIsNone(s.receive(None, 3, 4))

    def test_quantum_record(self):
        for lam in (0, .5, 1):
            r = s.measures(0, lam)
            self.assertAlmostEqual(r["full"], 1.)
            self.assertAlmostEqual(r["two"], lam)
            self.assertAlmostEqual(r["left"]+r["right"]+r["third"], 0.)
            self.assertAlmostEqual(r["timely"][0][0], (1+lam)/4)
            self.assertAlmostEqual(r["timely"][0][1], (1-lam)/4)

    def test_limit(self):
        self.assertTrue(s.safe(F(7, 9), F(0), F(1)))
        self.assertFalse(s.safe(F(1), F(0), F(1)))
        self.assertTrue(s.safe(F(1), F(32, 81), F(1)))
        self.assertTrue(s.safe(F(1), F(0), F(7, 9)))

    def test_own_error(self):
        row = s.release(1, 1)
        self.assertFalse(row["flags"])
        self.assertEqual(row["error"][0], "1")
        self.assertEqual(row["active"][1][0], 4096)
        # Active includes the error at the forced stage. Borrowed counts
        # only subsequent actions, e.g. ten after stage two of twelve.
        self.assertEqual(len(row["active"][1]), 11)
        self.assertEqual(row["borrowed"][1], [0]*10)
        for t, later in enumerate(row["borrowed"]):
            self.assertEqual(later, [0]*(12-t-1))
