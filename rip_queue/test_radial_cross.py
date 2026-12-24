"""A full two-level design at fixed f and g."""

import unittest
from . import radial_cross as c


class Cross(unittest.TestCase):
    def test_corner(self):
        for k in "AH":
            self.assertEqual(c.config(k * 3).counts, c.w.config(k, 7).counts)
        self.assertEqual(c.config("HAH").counts, (13, 11, 11, 7, 7))
        self.assertEqual(c.config("AHA").counts, (10, 14, 8, 7, 7))
        for bad in ["H", "AHHA", "HHAH", "HFA"]:
            with self.assertRaises(ValueError):
                c.config(bad)
