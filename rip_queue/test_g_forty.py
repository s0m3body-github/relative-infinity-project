"""Interference allocation closes on the original endpoints even for opposite signs."""

import unittest
import numpy as np
from . import g_forty as g


class Forty(unittest.TestCase):
    def test_midpoint(self):
        x = np.array([1.0 + 2j, 1.0 - 1j])
        y = np.array([-2.0 - 1j, 3.0 + 4j])
        d = np.array([[0.25j, 3.0], y - x - [0.25j, 3.0]])
        np.testing.assert_allclose(
            g.allocate(x, y, d).sum(axis=0), abs(y) ** 2 - abs(x) ** 2, atol=1.0e-13
        )
        np.testing.assert_allclose(g.allocate(x, y, d), -g.allocate(y, x, -d))

    def test_replay(self):
        self.assertEqual(len(g.trial()["trial"]), 52)
        self.assertAlmostEqual(g.LIMIT, 0.464)

    def test_interference(self):
        y = np.array([5.0, 10.0])
        alone = np.array([[4.0, 9.0], [3.0, 10.0], [4.5, 11.0]])
        cross = np.zeros((3, 3, 2))
        cross[0, 1] = [0.3, -0.4]
        ans = g.reversions(y, alone, cross, np.array([[0, 1], [0, 2]]))
        np.testing.assert_allclose(ans, [[2.3, 8.6], [3.5, 10.0]])

    def test_detectors(self):
        r = g.rec.read(g.ROOT / "forty.json")
        h = r["tests"]["H"]
        for n, count, passes in [("1", 113, 0), ("2", 6328, 0), ("3", 234136, 1)]:
            s = h["reversion_search"][n]
            self.assertEqual((s["trials"], s["passes"]), (count, passes))
        self.assertEqual(s["best"], [5, 6, 7])
        self.assertAlmostEqual(r["direct_replay"]["prediction"][61], s["minimum"], 11)
        self.assertEqual(len(r["direct_replay"]["prediction"]), 106)
