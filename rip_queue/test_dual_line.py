"""Conservation, arrival times, reciprocity and incoherent limit of two flight paths."""

import unittest

import numpy as np

from . import dual_line as dl


class Paths(unittest.TestCase):
    def test_trace_and_frequency(self):
        r = np.array([0.81, 0.69])
        x = np.zeros((2048, 2), complex)
        x[0, 0] = 1
        for alpha in (0, np.pi / 4, np.pi / 2, -np.pi / 4):
            m = dl.junction(alpha, 1)
            y, q = dl.trace(x, r, (3, 5), m)
            np.testing.assert_allclose(
                np.cumsum((abs(y) ** 2).sum(axis=1)) + q, 1, rtol=0, atol=2e-13
            )
            np.testing.assert_allclose(y[1:6], 0)
            np.testing.assert_allclose(y[:8, 1], 0)
            self.assertAlmostEqual(y[8, 1], -np.prod(np.sqrt(1 - r * r)) * m[0, 1])
            for w in (0.1, 0.8, 2.1):
                D = np.diag(np.exp(1j * w * np.array([3, 5])))
                z = D @ m @ D
                f = dl.response(r, z)
                np.testing.assert_allclose(f, f.T, atol=1e-14)
                np.testing.assert_allclose(f.conj().T @ f, np.eye(2), atol=2e-14)
                np.testing.assert_allclose(
                    np.exp(1j * w * np.arange(len(x))) @ y, f[:, 0], atol=3e-14
                )
                if alpha == 0:
                    np.testing.assert_allclose(np.diag(f), dl.es.factor(np.diag(z), r))
        with self.assertRaises(ValueError):
            dl.trace(x, r, (0, 1), m)
        with self.assertRaises(ValueError):
            dl.junction(0.5, 0)

    def test_energy_and_erasure(self):
        rng = np.random.default_rng(2026)
        a = rng.normal(size=(500, 2)) + 1j * rng.normal(size=(500, 2))
        r = np.array([0.16, 0.83])
        m = dl.junction(0.412, -1)
        y, q = dl.trace(a, r, (2, 6), m)
        np.testing.assert_allclose(
            np.cumsum((abs(y) ** 2).sum(axis=1)) + q,
            np.cumsum((abs(a) ** 2).sum(axis=1)),
            rtol=0,
            atol=1e-11,
        )
        for t in (
            r,
            np.zeros(2),
            np.array([0.9999, 0.9998]),
            np.array([1.0, 0.51]),
            np.ones(2),
        ):
            e = dl.erased(t, m, abs(a[1]) ** 2)
            self.assertTrue(np.all(e >= 0))
            self.assertAlmostEqual(e.sum(), ((1 - t**2) * abs(a[1]) ** 2).sum())
        energy = (1 - r**2) * abs(a[0]) ** 2
        total = 0.0
        for _ in range(500):
            b = (m**2) @ energy
            total = total + (1 - r**2) * b
            energy = r**2 * b
        np.testing.assert_allclose(dl.erased(r, m, abs(a[0]) ** 2), total, atol=2e-13)
        np.testing.assert_array_equal(
            dl.response(np.ones(2), dl.junction(0, 1)), np.eye(2)
        )

    def test_directions(self):
        if not dl.es.sw.LOCAL.is_dir():
            self.skipTest("Needs stored packets")
        for j, w in dl.es.sw.ar.laws.load(dl.es.sw.LOCAL, 34, 54.4).items():
            basis, g, x = dl.channels(w, dl.PAIRS[17], j)
            np.testing.assert_allclose(
                basis.conj().transpose(0, 2, 1) @ basis,
                np.broadcast_to(np.eye(2), (2, 2, 2)),
                atol=1e-10,
            )
            v, h = dl.es.projection(w, dl.PAIRS[17][0], j)
            np.testing.assert_allclose(basis[:, :, 0] * x[:, 0, None], v, atol=1e-11)
            np.testing.assert_allclose(g[:, 0], h)

    def test_isolated_dark_resonance(self):
        r = np.array([1.0, 0.63])
        f = dl.response(r, np.diag([1.0, -1.0]))
        np.testing.assert_allclose(f, np.eye(2))
