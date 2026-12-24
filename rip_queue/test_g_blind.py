"""A withheld forecast must not score any direct integral."""

import unittest
import numpy as np
from . import g_blind as g


class Blind(unittest.TestCase):
    def test_removed(self):
        names = np.array(
            ["34/105:upper", "36/n3/17:upper", "36/96:lower", "atom-A/n3/1:lower"]
        )
        np.testing.assert_array_equal(g.keep(names, 1718), [0, 0, 1, 0])
        with self.assertRaises(ValueError):
            g.keep(names, 90)
