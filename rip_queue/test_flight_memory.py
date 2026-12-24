"""Finite coherence cannot destroy probability or the zero-coupling wave."""

import unittest
import numpy as np
from . import flight_memory as fm


class Memory(unittest.TestCase):
    def test_loss_channels(self):
        rng = np.random.default_rng(907)
        b = rng.normal(size=7) + 1j * rng.normal(size=7)
        b /= np.linalg.norm(b)
        u = rng.normal(size=7)
        u /= np.linalg.norm(u)
        a = np.geomspace(0.000001, 0.9, 7)
        phi = np.linspace(-1.0, 1.0, 7)
        q = np.geomspace(0.1, 0.99, 7)
        r = (1 - a) / (1 + a)
        t = np.sqrt(1 - r * r)
        d = np.diag(q * np.exp(1j * phi))
        m = np.eye(7) - 2 * np.outer(u, u)
        z = d @ m @ d
        l = np.linalg.solve(np.eye(7) - np.diag(r) @ z, t * b)
        between = m @ d @ l
        v, var = fm.flight(b, a, phi, u, q)
        np.testing.assert_allclose(v, (r - 1) * b - t * (z @ l), atol=2e-13)
        np.testing.assert_allclose(
            var, (1 - q**2) * (abs(l) ** 2 + abs(between) ** 2), atol=2e-13
        )
        self.assertAlmostEqual((abs(b + v) ** 2 + var).sum(), 1.0)
        off, res = fm.flight(b, 0 * a, phi, u, q)
        np.testing.assert_array_equal(off, 0)
        np.testing.assert_array_equal(res, 0)
        same, zero = fm.flight(b, a, phi, u, 1.0)
        np.testing.assert_allclose(same, fm.rp.return_delta(b, a, phi, u), atol=2e-11)
        np.testing.assert_array_equal(zero, 0)
        full, var = fm.flight(b, a, phi, u, 0.0)
        np.testing.assert_allclose(full, (r - 1) * b, atol=2e-13)
        np.testing.assert_allclose(var, (1 - r * r) * abs(b) ** 2, atol=2e-13)
        with self.assertRaises(ValueError):
            fm.flight(b, a, phi, u, 1.1)

    def test_detector(self):
        if not fm.ds.sw.LOCAL.is_dir():
            self.skipTest("Needs archived hydrogen waves")
        d = fm.ds.et.search.Detector(fm.ds.sw.LOCAL, None, 34, 54.4)
        p = fm.rp.Profile(d, fm.rp.SHAPES[19])
        ids = np.array([110, 120, 143, 156, 185])
        rate = np.linspace(0.01, 0.5, len(ids))
        y = p.counts(*p.change(ids, rate))
        result, defect = fm.evaluate(d, 19, ids, rate, "angle")
        np.testing.assert_allclose(y, result[0], rtol=0.0, atol=2e-10)
        self.assertLess(defect, 1e-9)
        self.assertGreater(abs(y - result[1]).max(), 1e-5)
        self.assertGreater(abs(y - result[-1]).max(), 1e-5)
        z, _ = fm.evaluate(d, 19, ids, 0 * rate, "angle")
        np.testing.assert_allclose(
            z, np.broadcast_to(z[0], z.shape), rtol=0.0, atol=1e-12
        )
