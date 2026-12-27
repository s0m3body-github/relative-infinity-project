"""Preserve the negative forecast at six and distinguish spins from joint states."""
from unittest import TestCase
from . import order as o


class Order(TestCase):
    def test_six(self):
        self.assertEqual(o.c.path(0, "X")["six"], "+IXYZ")
        self.assertEqual(o.c.counts(6), [84, 42, 42, 84])
        self.assertEqual(o.c.counts(3), [42, 42, 42, 46])
        self.assertEqual(o.c.counts(4), [0, 0, 0, 18])

    def test_input(self):
        for d in range(1, 25):
            image = o.image(d)
            self.assertEqual(all(v[0] == "I" for v in image), d % 3 != 0)
            self.assertEqual(set(o.image(d, 2)), {"IIII"})
