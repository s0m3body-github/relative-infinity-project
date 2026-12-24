"""Third-shell errors stay side-specific with a common calibration."""

import unittest
import numpy as np
from . import g_third as t


class Third(unittest.TestCase):
    def test_cuts(self):
        rows = t.td.readings()
        self.assertEqual(len(rows), 20)
        y = np.array([v["observed"] for v in rows])
        self.assertEqual(t.score(1.25 * y, 1.25)["adjusted"]["passes"], 20)
        self.assertFalse(t.score(2 * y, 1.25)["common"]["feasible"])
        for r in ("pecs", "ccc"):
            self.assertEqual(
                t.score([v[r] for v in rows], 1.0)["original"]["passes"], 20
            )
