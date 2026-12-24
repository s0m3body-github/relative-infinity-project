"""Diagnostic continuation past the scale limit cannot update the original decision."""

import unittest
from . import g_relax as g


class Relax(unittest.TestCase):
    def test_strict(self):
        self.assertGreater(g.next_level(1.256123), 1.256123)
        self.assertLess(g.next_level(1.256123), 1.25614)
        with self.assertRaises(ValueError):
            g.next_level(1.23)
