"""Transfer the large coherent and cell library to a whole, enlarged atom."""

import unittest
import numpy as np
from . import coherence_extended as e


class Extended(unittest.TestCase):
    def test_exact_order(self):
        z = np.arange(2 * 5 * 2 * 3 * 2).reshape(2, 5, 2, 3, 2)
        b = np.arange(2 * 5 * 2 * 2 * 2).reshape(2, 5, 2, 2, 2)
        y = e.join(z, b)
        self.assertEqual(y.shape, (2, 5, 2, 5, 2))
        np.testing.assert_array_equal(y[1, 2, 0, 3:], b[1, 2, 0])
        with self.assertRaises(ValueError):
            e.join(z, b[:, :4])

    def test_nested(self):
        self.assertEqual(e.stages("coherent"), ("nominal",))
        self.assertEqual(e.stages("cell")[0], "both")
        self.assertEqual(e.stages("mixed")[-1], "nominal")
