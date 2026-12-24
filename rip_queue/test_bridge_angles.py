"""Finite choices of auxiliary angular limits must preserve earlier measurements."""

import unittest
from . import bridge_angles as b


class Angles(unittest.TestCase):
    def test_limit_selection(self):
        self.assertEqual(b.constraints("target", ()), [])
        self.assertEqual(
            b.constraints("target", (100, 140)),
            ["target/102:upper", "target/104:upper"],
        )
        with self.assertRaises(ValueError):
            b.constraints("target", (20,))
