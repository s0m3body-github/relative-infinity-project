"""One physical error spreads across bodies. Two need not act independently."""
from unittest import TestCase
from . import segment as s


class Segment(TestCase):
    def test_one_sign(self):
        for label in (1, 2, 4):
            self.assertEqual(s.polynomial([label], 3),
                             (64, {3: 112, 7: -48}))

    def test_cancel(self):
        # The same bit on two bodies flips both after correction, cancelling exactly.
        d, w = s.polynomial([3, 3], 2)
        self.assertEqual(w, {0: d})

    def test_spread(self):
        for k in "XYZ":
            m, masks = s.project(0, 12, k)
            self.assertEqual(sum(a.bit_count() % 2 for a in masks),
                             {"X": 160, "Y": 80, "Z": 80}[k])
            self.assertEqual(m, 1+(k == "Y"))

    def test_components(self):
        # Independently sum every column choice.
        self.assertEqual(s.polynomial([0, 1, 7, 7, 6, 2, 5], 3),
                         s.direct([0, 1, 7, 7, 6, 2, 5], 3))
