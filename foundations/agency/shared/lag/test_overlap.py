from unittest import TestCase
from fractions import Fraction as F

from .faults import lengths,plan
from .delay import codes
from .overlap import FRAME,histograms,universal


class Overlap(TestCase):
    def test_histories(self):
        word = (0,1,0,2,0)
        a,b = (histograms(word,d) for d in (1,2))
        self.assertEqual(len(a[0]),64)
        self.assertEqual(len(b[-1]),128)
        self.assertEqual(len(a[0].keys() & b[-1].keys()),8)
        # Sum the absolute residuals directly. The larger support puts less
        # mass on each common transcript. The first forecast used 1-8/64.
        tv = sum(abs(F(a[0][x],64)-F(b[-1][x],128))
                 for x in a[0].keys() | b[-1].keys()) / 2
        self.assertEqual(tv,F(15,16))

    def test_timing(self):
        for bound in range(1,17):
            for d in range(1,bound+1):
                self.assertEqual(len(set(codes(universal(bound),d))),16)

    def test_frame_damage(self):
        self.assertLess(lengths(plan(1))[1],3)
        self.assertGreaterEqual(lengths(FRAME)[1],3)
