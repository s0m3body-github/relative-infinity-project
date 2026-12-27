from itertools import product
from unittest import TestCase
from . import marker, spacing


class Spacing(TestCase):
    def test_supply(self):
        for length in range(8,41):
            k = spacing.run_size(length)
            self.assertLess(4**(k-1),2*length)
            self.assertGreaterEqual(4**k,2*length)
            self.assertGreaterEqual(128*length*spacing.supply(length,k),4**length)

    def test_words(self):
        q = marker.plan(128,64)
        words = spacing.book(q)
        self.assertTrue(marker.separated(words))
        self.assertEqual(len(words),1<<q.low)
        for word in words:
            self.assertEqual(sum(v in (1,2) for v in word[::2])%2,1)

    def test_gap(self):
        for kind,h in product(("arms","through"),(32,48,96)):
            row = spacing.trial(kind,h,4)
            self.assertFalse(row["flags"])
            self.assertEqual(row["mistakes"],row["steps"])
            self.assertGreater(4*row["unguarded"],row["seeds"])
