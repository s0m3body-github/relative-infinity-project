import unittest
import numpy as np
from . import motion as m, covariance as c, tracks as t


class Motion(unittest.TestCase):
    def test_envelope(self):
        r = c.load()["combined"]["omit3"]
        v = np.zeros((4, len(r)))
        v[:, -1] = 1.0
        v[:, 13:-1] = np.random.default_rng(16).normal(0, 0.01, (4, 48))
        d = m.bound(v[:, 13:], r)
        q = t.calibrate(v, r, 13)
        np.testing.assert_allclose(d["best"], (q[:, 0] - m.RA) / 0.04, atol=1e-8)
        q[:, 0] = np.clip(q[:, 0], m.RA - 0.08, m.RA + 0.08)
        x = np.linalg.lstsq(
            r[:, 1:13],
            -r @ np.column_stack([q[:, 0], np.zeros((4, 12)), v[:, 13:]]).T,
            rcond=None,
        )[0]
        q[:, 1:13] = x.T
        np.testing.assert_allclose(d["lower"], t.stat(q, r), atol=1e-7)
        self.assertGreater(d["lower"][0], 22.36)
        with self.assertRaises(ValueError):
            m.reduce([])
