"""The switch must be defined by the launch and reflection alone."""

import unittest
from . import geometry_switch as g


class Switch(unittest.TestCase):
    def test_choice(self):
        a, b = g.features(39096), g.features(34110)
        self.assertEqual(a["pair"], True)
        self.assertTrue(a["arc"] and b["arc"])
        self.assertTrue(a["isolated"] and not b["isolated"])
        self.assertFalse(a["local"])
        self.assertEqual(a["opposite-sign"], False)
        self.assertEqual(set(a), set(b))
