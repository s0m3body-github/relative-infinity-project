import unittest
import numpy as np
from . import drift as d, influence


class Drift(unittest.TestCase):
    def test_slope_covariance(self):
        x = np.arange(6.) - 2.5
        u = x / np.linalg.norm(x)
        A = np.eye(6) - 1/6
        B = A - np.outer(u, u)
        result = d.mix([A, B, B], 0.75)
        np.testing.assert_allclose(result, A @ np.linalg.inv(np.eye(6)+3*np.outer(u,u)) @ A)

    def test_forecast(self):
        a = np.random.default_rng(625).normal(size=(8, 41, 12))
        score = d.fit(a.reshape(-1,12).T @ a.reshape(-1,12))
        _, rss, det = influence.training(a.reshape(-1, 12))
        np.testing.assert_allclose(score, (rss, det))
        with self.assertRaises(ValueError):
            d.reduce([])

    def test_recorded_limits(self):
        for i,k in enumerate(("constant","linear","quadratic")):
            results = d.reference(i)
            _, records = influence.load()[k]
            np.testing.assert_allclose(results["visit"],sum(q["predictive"] for q in records),atol=.0002,rtol=1e-6)
