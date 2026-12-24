"""Multiplying by the positive 2p denominator preserves the sign."""

import unittest
from . import g_ratio as g


class Ratio(unittest.TestCase):
    def test_row(self):
        r = g.hypothesis()
        self.assertEqual(r[61]["upper"], 0.46860729)
        self.assertAlmostEqual(g.pe.st.h.km.ROWS[61]["upper"], 0.464, 14)
        self.assertEqual(r[61]["angle"], 40)
