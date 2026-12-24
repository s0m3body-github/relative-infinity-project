"""One-sided affine minorants on Bernstein coefficients."""

import unittest
import numpy as np
from . import radial_shared as u


class TestShared(unittest.TestCase):
    def test_line(self):
        b = np.array([[2.0, 1.0, 1.0, 1.0, 0.0], [-1.0, 1.0, 2.0, 3.0, 5.0]])
        line = u.line(b, 1e-9)
        self.assertTrue(np.all(line[:, 0] <= b[:, 0]))
        self.assertTrue(np.all(line[:, 1] <= [-2.0, 5.0]))
        np.testing.assert_allclose(
            line[:, 1], [-2.0, 4.0 + 1.0 / 3.0], rtol=0.0, atol=2e-8
        )
        for i, t in enumerate(np.linspace(0, 1, 5)):
            self.assertTrue(np.all((1 - t) * line[:, 0] + t * line[:, 1] <= b[:, i]))
