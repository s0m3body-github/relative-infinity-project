"""Check response bounds both with and without a comparison station."""
from unittest import TestCase
from math import comb
from .pairs import limits,census,programs


class Tables(TestCase):
    def test_blind(self):
        self.assertEqual(limits(4,2,2,[(2,1,1)]),(0,4))
        self.assertEqual(limits(4,2,2,[(2,2,0)]),(4,4))
        self.assertEqual(limits(4,2,2,[(2,2,2)]),(0,0))

    def test_incompatible(self):
        lo,hi = limits(2,1,1,[(1,1,1),(1,1,0)])
        self.assertGreater(lo,hi)

    def test_tiny(self):
        for size in (1,2,3):
            rows = [census(size,i,j) for i in range(size+1) for j in range(size+1)]
            self.assertEqual(sum(r["tables"] for r in rows),comb(size+15,15))
            self.assertTrue(all(not r["flags"] for r in rows))

    def test_biased_source(self):
        self.assertFalse(programs(3,5)["flags"])
