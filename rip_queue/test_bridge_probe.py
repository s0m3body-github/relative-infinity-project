"""Independent J=6 background changes at fixed angular or radial sizes."""

import unittest
from . import bridge_probe as q


class Probe(unittest.TestCase):
    def test_isolate(self):
        for k, r in [("low", (10, 11, 8)), ("high", (13, 14, 11))]:
            self.assertEqual(q.config(k).counts, r + (4,))
        self.assertEqual(q.config("g").counts, (10, 11, 8, 7, 4))
        self.assertEqual(q.config("repeat").counts, (13, 14, 11, 7))
        for name in q.KEYS:
            self.assertEqual(q.config(name).direct_through, 4)
