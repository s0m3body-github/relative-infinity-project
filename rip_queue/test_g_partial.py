"""Figure 6 gives theory shares. Preserve the higher-wave remainder."""

import unittest
from . import g_partial as p


class Percent(unittest.TestCase):
    def test_s(self):
        for name, values in p.paper().items():
            self.assertEqual(len(values), 16)
            self.assertTrue(33 < values[1] < 35)
            self.assertEqual(max(values), values[1])
            self.assertGreater(sum(values), 98.0)
            self.assertLess(sum(values), 101.0)
        self.assertAlmostEqual(p.paper()["PECS"][7], 2.329, 2)
