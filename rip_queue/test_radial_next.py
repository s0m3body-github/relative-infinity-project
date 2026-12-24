"""One step in radial order versus one step in angular order."""

import unittest
from . import radial_next as h


class Target(unittest.TestCase):
    def test_settings(self):
        for key in "AH":
            counts = h.w.config(key, 7).counts
            self.assertEqual(h.config(key, "h").counts, counts + (1,))
            self.assertEqual(h.config(key, "g").counts, counts[:-1] + (8,))
        with self.assertRaises(ValueError):
            h.config("A", "f")
