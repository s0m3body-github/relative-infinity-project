"""A change in the computational basis must keep the original controls live."""

import unittest
import numpy as np
from . import radial_restore as t


class Restore(unittest.TestCase):
    def test_mask(self):
        names = np.array(
            [
                "atom-H4/n3/17:upper",
                "atom-A4/0:lower",
                "atom-H7/61:upper",
                "atom-H7/8:lower",
                "atom-A7/65:upper",
                "atom-A7/65:lower",
                "atom-A/65:lower",
                "atom-A4/105:upper",
            ]
        )
        np.testing.assert_array_equal(t.retain(names, (65,)), [0, 0, 1, 1, 0, 0, 1, 0])
        np.testing.assert_array_equal(
            t.retain(names, (65, 8)), [0, 0, 1, 1, 0, 0, 1, 0]
        )
