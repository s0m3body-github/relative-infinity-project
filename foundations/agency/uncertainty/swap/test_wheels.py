from unittest import TestCase
from . import wheels as w


class Private(TestCase):
    def test_completeness(self):
        for size in (1,5,16):
            for digits in ((1,1),(2,3),(5,5)):
                leaves = [w.write(s,digits) for s in range(size)]
                self.assertEqual(len(set(leaves)),size)
                self.assertEqual(sum(end==0 for word,end in leaves), min(size,digits[0]*digits[1]))

    def test_horizon(self):
        self.assertEqual(w.price({3:1},8)["blocks"],2)
        self.assertIsNone(w.price({1:2},8)["blocks"])
        self.assertEqual(w.price({10:1},100)["blocks"],2)
