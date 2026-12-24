"""Provenance and sign of an added integrated constraint."""

import unittest
import numpy as np
from . import g_scale as g


class Row(unittest.TestCase):
    def test_scale(self):
        y = np.zeros((3, 106, 2))
        h = np.ones((3, 20))
        names, m, b = g.third({"atom-H": (y, h)})
        self.assertEqual(len(names), 40)
        self.assertEqual(names[35], "atom-H/n3/17:upper")
        self.assertAlmostEqual(b[35], 0.04250650936, 9)
        self.assertTrue((m[35] == -1).all())
        self.assertTrue((m[34] == 1).all())
        self.assertLess(b[34], 0)

    def test_selection(self):
        names = np.array(
            [
                "atom-H/n3/17:upper",
                "atom-A/n3/17:upper",
                "atom-H/105:upper",
                "34/n3/17:upper",
                "atom-H4/n3/16:upper",
                "atom-H/96:lower",
            ]
        )
        np.testing.assert_array_equal(
            g.pick(names, 1718, "absent", "single"), [1, 0, 0, 1, 0, 1]
        )
        np.testing.assert_array_equal(
            g.pick(names, 1718, "merged", "none"), [0, 0, 1, 1, 0, 1]
        )
        np.testing.assert_array_equal(
            g.pick(names, 1718, "relative", "all"), [1, 1, 0, 1, 1, 1]
        )
