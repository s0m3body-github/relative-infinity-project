import unittest
import numpy as np
from . import transfer as t, radio as r


class Transfer(unittest.TestCase):
    def test_exact_gain_free_signal(self):
        y = r.archive(r.TRAIN)
        basis = t.basis("exp", 112)
        train = t.design(y, 4.85, 1.0, basis)
        truth = t.predict(train, 9, 3)
        p = y.mean(abs(truth) ** 2)
        best = t.choose(y, train, p)
        self.assertAlmostEqual(best["full"]["loss"], 0, 12)
        self.assertEqual(best["full"]["profile"], 9)
        self.assertLess(best["full"]["loss"], best["round"]["loss"])

    def test_reject_incomplete(self):
        with self.assertRaises(ValueError):
            t.panel("exp", "primary", [])
        with self.assertRaises(ValueError):
            t.combine([])

    def test_visibility_normalization(self):
        y = r.archive(r.HOLD)
        i, j, k = r.triples(y)
        S = t.evaluate(y, np.ones_like(y.z), True)
        np.testing.assert_allclose(S["signed"], 1 - y.observed)
        np.testing.assert_allclose(
            S["closure_real"], (1 - y.z[i] * y.z[j] * y.z[k].conj()).real
        )
