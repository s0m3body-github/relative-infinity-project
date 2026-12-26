"""Numerical targets in the submitted note, and adverse controls."""
from unittest import TestCase
from . import certificate as c


class Quantum(TestCase):
    def test_given_results(self):
        for suffix in ("40","40b"):
            y = c.load(suffix)
            for sides,n in ((1,16),(2,33)):
                result = c.assess(y, sides, n)
                self.assertEqual(result["lower"], n)
                self.assertTrue(result["accepted"])
                self.assertGreater(result["buffer"], .00006)
                self.assertEqual(result["labels"], 3)
                self.assertTrue(result["passive_excluded"])
                self.assertEqual(c.lower(y, sides, ".015")[0], 14 if sides==1 else 29)

    def test_bad_gram_and_conjugation(self):
        raw = c.witness(16)
        with self.assertRaises(ArithmeticError):
            c.check(16, 1, [-1, *raw[1:]], 10**6)
        with self.assertRaises(ArithmeticError):
            c.check(16, 1, raw, 10**6, orientation=-1)
        self.assertEqual(c.check(16,1,raw,10**6)[0],
                         c.check(16,1,c.reverse(raw),10**6,orientation=-1)[0])

    def test_lower_can_weaken(self):
        for suffix in ("20","20b"):
            self.assertEqual(c.lower(c.load(suffix), 2, ".01")[0], 32)

    def test_calendar(self):
        self.assertEqual([c.cap(n) for n in (1,100,10000,1000000)], [10,93,926,9256])
