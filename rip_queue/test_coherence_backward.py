"""The 2s and 2p contributions must retain their spin and magnetic normalization."""

import unittest
import numpy as np
from . import coherence_backward as b


class Backward(unittest.TestCase):
    def test_spin(self):
        waves = np.zeros((33, 3, 2), complex)
        waves[0] = [[2, 1], [1j, 1], [2, 1]]
        waves[7] = [[0, -1], [-1j, 1], [0, 0]]
        np.testing.assert_allclose(b.counts(waves), [1.0, 6.5])
        doubled = 2 * waves
        np.testing.assert_allclose(
            b.terms(waves, doubled).sum(axis=0), 3 * b.counts(waves)
        )
