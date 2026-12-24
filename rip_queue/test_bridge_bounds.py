"""Ensure nominal conditions and separation are still counted before the new rows."""

import unittest
from . import bridge_bounds as b


class Bounds(unittest.TestCase):
    def test_scopes(self):
        for key in ["A", "B", "AB"]:
            for drop in (False, True):
                self.assertEqual(
                    b.count(key, drop),
                    1718 + len(key) * 64 - (22 + len(key)) * int(drop),
                )
        self.assertEqual(b.count("AB", False), 1846)
