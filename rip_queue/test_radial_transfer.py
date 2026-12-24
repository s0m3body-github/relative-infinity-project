"""The transfer must retain A4 and remove H4 and all direct totals."""

import unittest
import numpy as np
from . import radial_transfer as t


class Transfer(unittest.TestCase):
    def test_select(self):
        names = np.array(
            [
                "atom-H4/n3/17:upper",
                "atom-A4/0:lower",
                "atom-H7/61:upper",
                "atom-H7/8:lower",
                "atom-A7/65:upper",
                "atom-H/0:upper",
                "atom-A4/105:upper",
            ]
        )
        np.testing.assert_array_equal(t.pick(names, False), [0, 1, 1, 0, 0, 1, 0])
        np.testing.assert_array_equal(t.pick(names, True), [0, 1, 1, 1, 0, 1, 0])
