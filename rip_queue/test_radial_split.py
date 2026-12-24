"""Interference, addition of intensities and the anchored 40 degree control."""

import unittest
import numpy as np
from . import radial_split as s


class TestSplit(unittest.TestCase):
    def test_expansion(self):
        b = np.array([0.1 + 0.2j, 1.0 - 0.1j])
        q = np.array([[0.4 - 0.2j, -0.2j], [0.8j, -0.3 + 0.1j]])
        parts = s.expand(b, q, [0.3, 0.7])
        np.testing.assert_allclose(
            parts.sum(axis=0), np.array([0.3, 0.7]) @ abs(b + q) ** 2, atol=1.0e-15
        )
        self.assertLess(parts[1, 1], 0)

    def test_earlier(self):
        for k in "AH":
            a, b = [s.r.load(k, n) for n in (0, 4)]
            y = s.compare(a, b)
            ref = s.r.rec.read(s.r.rec.ROOT / "forty.json")["tests"][k]
            np.testing.assert_allclose(
                y["parts"], ref["parts"][:2], atol=1.0e-11, rtol=0.0
            )
            np.testing.assert_allclose(y["by_j"], ref["by_j"], atol=1.0e-11, rtol=0.0)
