"""Small checks for a common normalization across nonnegative event probabilities."""

import unittest
import numpy as np
from . import packet_certificate as cert
from .packet_screen import game


class Bounds(unittest.TestCase):
    def test_rounding_cannot_hide_a_cancellation(self):
        # 0.1 * 10 is slightly above one in binary64, even though its rounded product is one.
        self.assertGreater(
            cert.round_up(np.array([1.0]), np.array([10.0]), 0.1, "upper")[0], 0.0
        )
        for side in ("lower", "upper"):
            self.assertGreaterEqual(
                cert.round_up(np.array([1.0]), np.array([2.0]), 0.5, side)[0], 0.0
            )

    def test_pricing_the_omitted_columns(self):
        r = game(["a", "b"], np.array([[1.0, -2.0, 0.25], [-2.0, 1.0, 0.25]]))
        self.assertGreater(r["lower"], 0)
        t = game(["a", "b"], np.array([[1.0, -2.0, -0.1], [-2.0, 1.0, 0.05]]))
        self.assertLess(t["verified_upper"], 0)
