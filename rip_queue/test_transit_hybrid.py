"""Replace only one complete J column before reconstructing the detector."""

import unittest
import numpy as np
from . import transit_hybrid as h


class Swap(unittest.TestCase):
    def test_map(self):
        old = {
            "visible": [0, 1, 13],
            "labels": np.array([[0, 13], [1, 13], [13, 12], [13, 14]]),
        }
        new = {
            "visible": [0, 1, 14],
            "labels": np.array([[0, 13], [1, 13], [14, 14], [14, 12]]),
        }
        self.assertEqual(h.mapping(old, new), [(0, 0), (1, 1), (2, 3), (3, 2)])
        with self.assertRaises(ValueError):
            h.mapping(old, {**new, "labels": new["labels"][:-1]})
