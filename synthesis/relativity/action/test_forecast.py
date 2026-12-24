import unittest
import numpy as np
from . import forecast as f


class Forecast(unittest.TestCase):
    def test_exact_conditional(self):
        rng = np.random.default_rng(77)
        X = rng.normal(size=(83, 7))
        Z = rng.normal(size=(83, 6))
        v = rng.normal(size=6)
        y = Z @ v
        trained = np.arange(83) < 50
        valid = np.ones(83, bool)
        P = f.difference(X, Z, trained, valid)
        b = np.linalg.lstsq(X[trained], y[trained], rcond=None)[0]
        d = y[~trained] - X[~trained] @ b
        h = X[~trained]
        c = np.eye(len(d)) + h @ np.linalg.inv(X[trained].T @ X[trained]) @ h.T
        self.assertAlmostEqual(
            d @ np.linalg.solve(c, d) + np.linalg.slogdet(c)[1], v @ P[0] @ v + P[1]
        )
        valid[66] = False
        Z[66] += 1e6
        np.testing.assert_allclose(
            f.difference(X, Z, trained, valid)[0],
            f.difference(X[valid], Z[valid], trained[valid], np.ones(82, bool))[0],
        )

    def test_unsupported(self):
        rows = {
            "group": np.array(["A", "B", "C", "A", "B", "D"]),
            "mjd": 57405 + np.arange(6) * 365.25,
        }
        train, valid = f.split(rows, 2)
        self.assertEqual(list(valid), [True, True, False, True, True, True])
        self.assertFalse(train[2])
        with self.assertRaises(ValueError):
            f.reduce([])
