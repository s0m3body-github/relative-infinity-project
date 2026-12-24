"""Path decompositions close for complex admittances and interfering amplitudes."""

import unittest
import numpy as np
from . import radial_resolve as t


class Resolve(unittest.TestCase):
    def test_denominator(self):
        num = np.array([1.0 + 2j, 3.0 + 4j])
        beta = np.array([[0.4 - 1j, 0.7 + 2j], [0.8 + 1j, 0.1 - 0.2j]])
        inc = t.increment(num, beta)
        a, b = num / beta.sum(axis=1)
        self.assertAlmostEqual(sum(inc), b - a)
        np.testing.assert_allclose(
            inc, -t.increment(num[::-1], beta[::-1]), atol=1.0e-14
        )
        np.testing.assert_allclose(t.increment(num, beta[:, ::-1])[1:], inc[:0:-1])
        with self.assertRaises(ValueError):
            t.increment(num, -beta)

    def test_anchored(self):
        d = t.compare(4, 12)
        self.assertLess(d["error"], 1.0e-10)
        np.testing.assert_allclose(
            np.sum(d["terms"], axis=(0, 1, 2)), d["change"], atol=1.0e-10
        )
        self.assertAlmostEqual(
            d["change"][2], 0.004553867939028532 - 0.0019518709083759783, places=11
        )
        self.assertAlmostEqual(
            t.s.excess(d["change"][:2]),
            0.0010674218817842383 - 0.00007409981338805026,
            places=11,
        )
