"""Preserve fixed strengths while allowing a new choice of encounter probabilities."""

import unittest
import numpy as np
from . import flight_stability as st


class Stability(unittest.TestCase):
    def test_select(self):
        stride = st.fs.STRIDE
        ids = np.array([0, 8, 103, 116])
        flags = st.selector(ids, (0, 1, 7), False)
        self.assertEqual(flags.tolist(), [True, False, True, True] * 3)
        self.assertTrue(st.selector(ids, (0, 1, 7), True).all())
        idx = st.ids_for(ids, (0, 1, 7))
        self.assertEqual(
            idx.tolist(),
            [
                0,
                8,
                103,
                116,
                stride,
                stride + 8,
                stride + 103,
                stride + 116,
                7 * stride,
                7 * stride + 8,
                7 * stride + 103,
                7 * stride + 116,
            ],
        )
