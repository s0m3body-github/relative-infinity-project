"""Both full fits must be frozen before applying the next orbital change."""

import unittest
from . import coherence_follow as f


class Frozen(unittest.TestCase):
    def test_schedule(self):
        for n in (0, 34, 36):
            self.assertEqual(len(f.schedule(n)), 12)
        with self.assertRaises(ValueError):
            f.record({"cases": {}})
