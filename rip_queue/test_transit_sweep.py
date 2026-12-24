"""Refits use a single response prescription across all energies and controls."""

import unittest
import numpy as np
from . import transit_sweep as ts


class Sweep(unittest.TestCase):
    def test_pool(self):
        for n in (False, True):
            ids = ts.bank(n)
            self.assertTrue(np.all(np.diff(ids) > 0))
            self.assertTrue(
                all(
                    ts.tp.rp.RESOLVED[i % 192] and ts.tp.rp.MODE[i % 192] != 3
                    for i in ids
                )
            )
            self.assertTrue({k % 61440 for k, w in ts.tp.components()} <= set(ids))
        self.assertEqual(len(ts.bank(False)), 43)
        self.assertGreater(len(ts.bank(True)), 65)
        self.assertEqual(len(ts.tp.columns()), 826)
