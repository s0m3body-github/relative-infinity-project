"""A path needed for the Williams integral can be optional under the merged cut."""

import unittest
import numpy as np
from . import finite_paths as paths


class Mass(unittest.TestCase):
    def test_optical_support(self):
        y = np.ones((2, 106, 2))
        y[:, 105, 0] = [2.2, 2.9]
        data = {"34": (y, None)}
        labels = np.array(["34/105:lower", "34/105:upper"])
        for name, value in [("merged", 0.0), ("williams", 0.5)]:
            x = np.zeros((2, 2))
            paths.pref.replace(labels, x, data, name)
            r = paths.minimum(data, labels, x, np.zeros(2), [0, 1], [1], name)
            self.assertAlmostEqual(r["lower"], value)
            self.assertAlmostEqual(r["estimate"], value)

    def test_incident_crossing(self):
        from . import finite_crossing as paths

        for i, j in [(1420, 19), (364, 37)]:
            self.assertTrue(paths.crosses("two", (i, j, 1.0)))
            self.assertFalse(paths.crosses("two", (i, j, 0.0)))
            self.assertFalse(paths.crosses("two", (1.0, i, j, 1.0)))
