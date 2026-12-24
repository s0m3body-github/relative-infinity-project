"""Controls on pooling fixed responses across several beam settings."""

import unittest
import numpy as np
from . import resolved_transfer as rt


class Transfer(unittest.TestCase):
    def test_control_selection(self):
        rows = rt.controls()
        self.assertEqual(len(rows), 134)
        self.assertEqual(sum(rt.keep(label, (100, 50, 54)) for label in rows), 128)
        self.assertEqual(sum(rt.keep(label, (50,)) for label in rows), 56)

    def test_weights(self):
        x = np.array([[[1.0, 2.0], [10.0, 5.0]], [[9.0, 10.0], [36.0, 9.0]]])
        a = rt.pool(x, [(0, 0.25), (1, 0.75)])
        np.testing.assert_allclose(a, [[7, 8], [29.5, 8]])
        with self.assertRaises(ValueError):
            rt.pool(x, [(1, -1.0), (0, 2.0)])
