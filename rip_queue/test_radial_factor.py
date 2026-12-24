"""Single-orbital increments and closure of the crossed calculation."""

import unittest
import numpy as np
from . import radial_factor as f


class Factor(unittest.TestCase):
    def test_increments(self):
        y = {k: np.array([k.count("H"), k.count("H") ** 2]) for k in f.CORNERS}
        dif = f.effects(y)
        for tag in "spd":
            d = np.stack(list(dif[tag].values()))
            np.testing.assert_array_equal(d[:, 0], np.ones(4))
            np.testing.assert_array_equal(np.sort(d[:, 1]), [1, 3, 3, 5])

    def test_replay(self):
        y = f.panel("AAA")
        self.assertLess(y["error"], 1.0e-9)
        self.assertGreater(y["values"][5], 0.0)
