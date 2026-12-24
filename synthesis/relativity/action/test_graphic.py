import unittest
import numpy as np
from . import graphic as g


class Figure(unittest.TestCase):
    def test_association_ignores_residual(self):
        bat = np.array([58000.0, 58001.0, 58001.00003])
        group = np.array(["GBT_LBAND_GUPPI"] * 3)
        s = np.array([20.0, 26.0, 40.0]) * 1e-6
        e = g.w.sigma(s, group) * 1e6
        rows = np.column_stack(
            [bat[[0, 0, 2]], np.array([-18.0, 400.0, 14.0]), e[[0, 0, 2]]]
        )
        self.assertEqual(list(g.associate(rows, bat, s, group)), [0, 0, 2])
        rows[-1, 0] = bat[1]
        with self.assertRaises(ValueError):
            g.associate(rows, bat, s, group)

    def test_repeat(self):
        raw = np.array(
            [
                [58000.0, 4.0, 5.0],
                [58000.0 + 1e-9, 4.0, 5.0],
                [58000.0, 8.0, 5.0],
                [58002.0, 4.0, 5.0],
            ]
        )
        self.assertEqual(list(g.distinct(raw)), [0, 2, 3])
