import unittest
import numpy as np
from . import influence as f


class Predict(unittest.TestCase):
    def test_refit_uncertainty(self):
        rng = np.random.default_rng(16)
        X = rng.normal(size=(130, 11))
        y = rng.normal(size=130)
        A = np.column_stack([X, -y])
        all, base, vol = f.training(A)
        fold, left, smaller = f.training(A[:117])
        coeff = np.linalg.lstsq(X[:117], y[:117], rcond=None)[0]
        np.testing.assert_allclose(fold, coeff)
        pred = y[117:] - X[117:] @ fold
        C = np.eye(13) + X[117:] @ np.linalg.inv(X[:117].T @ X[:117]) @ X[117:].T
        self.assertAlmostEqual(
            base - left + vol - smaller,
            pred @ np.linalg.solve(C, pred) + np.linalg.slogdet(C)[1],
        )
        with self.assertRaises(ValueError):
            f.reduce([])
