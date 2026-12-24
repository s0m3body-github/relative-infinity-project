"""Fixed five-angle exclusion, with no optimization or absolute integral endpoints."""

import unittest
import numpy as np
from . import packet_study as st, packet_exact as pe


class Forward(unittest.TestCase):
    def test_population_floor_from_four_normalized_counts(self):
        rows = st.h.km.ROWS
        self.assertEqual(
            [(rows[j]["angle"], rows[j]["channel"]) for j in (46, 96, 98, 99, 102)],
            [
                (15, "lam"),
                (20, "p_over_Q"),
                (60, "p_over_Q"),
                (70, "p_over_Q"),
                (100, "p_over_Q"),
            ],
        )
        self.assertTrue(all(rows[j]["priority"] for j in (46, 96, 98, 99, 102)))
        self.assertEqual(rows[46]["upper"], 0.22)
        for n, floor, weights in [
            (
                "34",
                0.24914,
                [1.4950695754, 26.6630494342, 21.9466835039, 98.6976365489],
            ),
            (
                "36",
                0.24085,
                [1.9642169220, 33.0003871885, 37.3239746665, 95.5732210626],
            ),
        ]:
            for path, size in [(st.ROOT, 17098), (st.ROOT / "coupled", 16826)]:
                with self.subTest(n=n, folder=str(path)), np.load(
                    path / "nominal" / (n + ".npz")
                ) as file:
                    y = file["counts"]
                    self.assertEqual(y.shape, (size, 106, 2))
                    residual = pe.Q * pe.pair(y[:, 46], floor, "upper")
                    for j, w in zip((96, 98, 99, 102), weights, strict=True):
                        side = "lower" if j == 96 else "upper"
                        residual += pe.integer(w) * pe.pair(
                            y[:, j], rows[j][side], side
                        )
                    self.assertLess(max(residual), 0)
