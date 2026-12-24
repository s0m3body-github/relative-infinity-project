import unittest
import numpy as np
from . import covariance as c


class SharedNoise(unittest.TestCase):
    def test_partial(self):
        a = np.array([0.0, 2.0])
        b = np.array([1.0])
        H = c.fraction(a, [2.0, 2.0], b, [4.0])
        np.testing.assert_allclose(H, np.full((2, 1), 2**-0.5))
        np.testing.assert_allclose(c.fraction(a, [2.0, 2.0], a, [2.0, 2.0]), np.eye(2))
        np.testing.assert_allclose(c.fraction(a, [2.0, 2.0], b + 10, [4.0]), 0)
        W = c.whiten(H, 0.85)
        V = np.eye(3)
        V[:2, 2:] = H * 0.85
        V[2:, :2] = H.T * 0.85
        np.testing.assert_allclose(W @ V @ W.T, np.eye(3), atol=1e-12)
        with self.assertRaises(ValueError):
            c.whiten(H, 1)

    def test_transport(self):
        W = c.transform([(np.array([0, 2]), np.array([[2, 1], [1, 1]]))])
        x = np.array([[1.0], [2.0]])
        W(np.array([True, False, True]), x)
        np.testing.assert_allclose(x, [[4], [3]])
        with self.assertRaises(ValueError):
            W(np.array([True, True, False]), x)

    def test_scored(self):
        from . import shared, refit as f

        p = f.grid(2, 5)
        I = lambda m: m * 0 + 1.425
        pairs = shared.score(p, "alternate", I, 13.85, 5)
        self.assertAlmostEqual(max(pairs["example"]["measured"]), 20.53, delta=0.1)
        self.assertGreater(max(pairs["example"]["combined"]), 40)
        self.assertGreater(pairs["counts"]["joint"], 0)
        self.assertEqual(pairs["counts"]["complete"], 0)
        with self.assertRaises(ValueError):
            shared.reduce([])

    def test_old_output(self):
        from . import shared, archive

        v = np.eye(62)
        shifts = shared.prediction(v)
        np.testing.assert_allclose(
            shifts[[*range(9), 10, 11, 12]], np.eye(12), atol=1e-8
        )
        np.testing.assert_allclose(
            shifts[9, -4:], archive.PROFILES["main"]["bias"], atol=1e-7
        )
        np.testing.assert_allclose(shifts[-1], 0)

    def test_log_score(self):
        from . import predict

        a = np.array([1.0, -2.0, 4.0, 0.7])
        b = np.array([0.5, -1.0, 3.0, 1.0, -0.2])
        H = np.eye(4, 5) * 0.8
        self.assertAlmostEqual(predict.score(a, b, H), predict.score(b, a, H.T))
        self.assertAlmostEqual(predict.score(a, b, H * 0), 0)
        self.assertGreater(predict.score(a, b, H), 0)
        q = predict.residual_basis(np.arange(len(a)))
        np.testing.assert_allclose(q.T @ q, np.eye(2), atol=1e-12)
        np.testing.assert_allclose(q.T @ np.arange(4), 0, atol=1e-12)
