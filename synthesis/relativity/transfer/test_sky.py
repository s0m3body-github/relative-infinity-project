import unittest
import numpy as np
from . import sky as s
from . import arrival as a


class Sky(unittest.TestCase):
    def test_grid(self):
        for k in (0, 1):
            xyz = s.directions(np.arange(s.POINTS), k)
            np.testing.assert_allclose(np.sum(xyz**2, axis=1), 1.0, atol=2e-14)
            self.assertLess(np.linalg.norm(xyz.mean(axis=0)), 1.0e-5)

    def test_weights(self):
        pts = a.SKY[:1]
        delay = s.delays(pts)
        np.testing.assert_allclose(delay[0], a.DELTA - a.DELTA[1], atol=1.0e-11)
        for law in ["tensor", "vector"]:
            w = s.null(pts, law)
            np.testing.assert_allclose(
                w[0] @ a.response(law, 1.0)[:, :, 0], 0.0, atol=1e-14
            )
            np.testing.assert_allclose((w * w).sum(axis=1), 1.0)

    def test_sign_and_frequency(self):
        z = s.load()
        pts = a.SKY[:1]
        slow = 1.1
        w = s.null(pts, "tensor")[0]
        proj = (
            z
            * np.exp(2j * np.pi * a.FREQ[None, :] * slow * s.delays(pts)[0, :, None])
            * w[None, :, None]
        )
        for k in [1, 2]:
            forecast = s.evaluate(z, pts, slow)[f"tensor/{k}"]
            self.assertAlmostEqual(
                a.score(proj, k)["squared_distance"], forecast[0], places=8
            )
        self.assertRaises(ValueError, s.reduce, [])
