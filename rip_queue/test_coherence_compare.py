"""Always use the complete calibration, including the bare control."""

import unittest
from . import coherence_compare as c


class Compare(unittest.TestCase):
    def test_decode(self):
        for i, k in ((0, "coherent"), (c.lib.OFFSET, "cell")):
            self.assertEqual(c.decode(i + 97), (0, 97, k))
            self.assertEqual(c.decode(i), (0, 0, k))
        with self.assertRaises(ValueError):
            c.decode(2 * c.lib.OFFSET)

    def test_inside(self):
        self.assertEqual(c.inside(-1.0, 0.99), -0.99)
        self.assertIsNone(c.inside(None, 0.99))
        with self.assertRaises(ValueError):
            c.inside(1.0, 1.01)
