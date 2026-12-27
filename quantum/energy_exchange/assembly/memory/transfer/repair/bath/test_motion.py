"""Motion must determine every carrier contact including changes in flight direction."""
from fractions import Fraction as F
from unittest import TestCase
from . import motion as m


class Carrier(TestCase):
    def test_cells(self):
        for v in (F(0), F(-1, 3), F(5), F(1, 4), F(1, 12)):
            cells = list(m.cells(v))
            self.assertEqual(sum(b-a for a, b, _, _ in cells), m.T*v.denominator)
            for a, b, count, hits in cells[::5]:
                x = F(a+b, 2*m.T*v.denominator)
                self.assertEqual((count, hits), m.direct(v, x))

    def test_long(self):
        # Return by twice the common period works even for denominator three.
        for v in (F(1, 3), F(-1, 3), F(1, 4)):
            self.assertTrue(all(m.silent(z) for _, _, _, z in m.cells(v, 24)))

    def test_anchors(self):
        for v in (F(0), F(-1, 2), F(7, 4), F(5)):
            self.assertTrue(all(m.silent(z) for _, _, _, z in m.cells(v)))

    def test_speed_translation(self):
        for v in (F(-1, 3), F(2, 5), F(5)):
            def signatures(u):
                return [(a, b, [i % 2 for i in hits[:3]]) for a, b, _, hits in m.cells(u)]
            self.assertEqual(signatures(v), signatures(v+2*m.T))
