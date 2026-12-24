"""Restrictions distinguish a derived distance from the earlier adjustable spread."""

import unittest
import numpy as np
from . import geometry_all as ga


class Complete(unittest.TestCase):
    def test_strict(self):
        stride = ga.pr.STRIDE
        a = np.array([0, 39072, stride + 39072, 3 * stride + 18306, 4 * stride + 26865])
        f = ga.masks(a)
        np.testing.assert_array_equal(
            f["fixed-boundary"], [True, True, False, True, True]
        )
        np.testing.assert_array_equal(
            f["separate-natural"], [True, True, False, False, True]
        )
        np.testing.assert_array_equal(f["unmatched"], [True, True, False, False, False])
        t = ga.columns()
        self.assertEqual(len(t), 570)
        self.assertEqual(len(ga.use(t, "main")), 560)
        self.assertEqual(len(ga.use(t, "nominal")), 314)
        self.assertEqual(len(ga.use(t, "ten")), 442)
