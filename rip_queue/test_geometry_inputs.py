"""Intervene on phase, contact and incident factors separately and jointly."""

import unittest
from . import geometry_inputs as g


class Inputs(unittest.TestCase):
    def test_isolate(self):
        a = dict(energy=1, start=2, outgoing=3)
        b = dict(energy=4, start=5, outgoing=6)
        self.assertEqual(
            g.replace(a, b, ("energy",)), dict(energy=4, start=2, outgoing=3)
        )
        self.assertEqual(a["energy"], 1)
        self.assertEqual(len(g.groups()), 8)
