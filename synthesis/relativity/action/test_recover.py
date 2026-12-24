import unittest
import numpy as np
from . import recover as r


class Recovery(unittest.TestCase):
    def test_synthetic(self):
        rng = np.random.default_rng(42)
        X = rng.normal(size=(320, 21))
        X[:, 3] = X[:, 1]
        Z = rng.normal(size=(320, 11))
        Y = Z[:, 6] * -1.2 + X[:, 5] * 0.002
        b = r.fit(X, Z, Y, np.ones(len(X), bool))
        self.assertAlmostEqual(b["delta"][6], -1.2, places=8)
        self.assertLess(b["rms"], 1.0e-10)
        self.assertGreater(
            r.fit(X, Z, Y, np.ones(len(X), bool), [0.0, 0.0])["rms"], 0.1
        )
