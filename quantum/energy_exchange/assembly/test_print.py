"""Preserve the measured and theory discrepancies even if inversion succeeds."""
import unittest
import numpy as np
from . import print_check as p
from . import walk as w


class Printed(unittest.TestCase):
    def test_preserve_first(self):
        for i in range(4):
            j, _, u, fit, t = w.SETTINGS[i]
            z = p.printed(i)
            a = p.compare(i, fit, u, t, z)
            if i == 0:
                self.assertGreater(a["max_bins"], 31)
                self.assertLess(a["interval"][1], -.03)
            if i == 1:
                self.assertLess(w.compare(w.walk(23, j, u, t), w.extract(i), w.CAP[i])["interval"][1], 0.)
            if i == 3:
                self.assertLess(w.compare(w.walk(23, j, u, t), w.extract(i), w.CAP[i])["center_residual"], -.96)

    def test_mask(self):
        mask = p.held()
        self.assertTrue(np.all(mask == mask.T))
        self.assertTrue(np.all(mask == mask[::-1, ::-1]))
        self.assertTrue(np.all(mask.diagonal()))

    def test_synthetic(self):
        i = 1
        z = np.floor(100*w.walk(23, 167.8, 217., 3.)/w.CAP[i]).clip(0, 99).astype(int)
        row = p.inverse(i, "inverse", w.histogram(z, w.CAP[i]))
        self.assertLess(row["held_bins"], 2.)
