"""The fixed pair of distributions must cover all 1,038 constraints."""

import unittest
from . import coherence_reserved as r


class Reserved(unittest.TestCase):
    def test_require_complete(self):
        with self.assertRaises(ValueError):
            r.record({"cases": {}})
        for n in (0, 34, 36):
            self.assertEqual(len(r.schedule(n)), 12)
