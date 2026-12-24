"""Preserve original centers, folds and the dimensional scale sensitivities separately."""

import unittest
from . import bridge_expanded as x


class Expanded(unittest.TestCase):
    def test_scopes(self):
        for name, n in [(694, 6), (950, 10), (1718, 22)]:
            self.assertEqual(x.keep(name, False), name - n)
            self.assertEqual(x.keep(name, True), name - 24 * n)
        with self.assertRaises(ValueError):
            x.keep(1717, False)
