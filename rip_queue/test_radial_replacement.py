"""Preserve repeated observations and distinguish omissions from new evidence."""

import unittest
import numpy as np
from . import radial_replacement as t


class Replacement(unittest.TestCase):
    def test_mask(self):
        names = np.array(
            [
                "atom-H4/n3/17:upper",
                "atom-A4/0:lower",
                "atom-H7/61:upper",
                "atom-A7/65:upper",
                "atom-H/0:upper",
            ]
        )
        np.testing.assert_array_equal(t.corner(names, "seven"), [0, 0, 1, 1, 1])
        np.testing.assert_array_equal(t.corner(names, "old"), [1, 1, 0, 0, 1])
        np.testing.assert_array_equal(t.corner(names, "both"), np.ones(5))
        with self.assertRaises(ValueError):
            t.corner(names, "trim")
