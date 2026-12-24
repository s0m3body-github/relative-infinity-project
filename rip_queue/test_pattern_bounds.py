"""Calibration-independent bounds at 54.4 eV."""

import unittest

import numpy as np

from . import pattern_bounds as pb
from . import pattern_sweep as sw


class Bounds(unittest.TestCase):
    def test_exact_pole_requires_subdivision(self):
        z = np.ones((1, 1, 1), complex)
        op = pb.Block(z, z, z.reshape(1, 1), z)
        self.assertIsNone(pb.disk(op, 0, 1.1))
        for t in (0, -0.5, 0.6):
            center, err = pb.disk(op, t, 0.1)
            for x in np.linspace(t - 0.1, t + 0.1, 101):
                self.assertLessEqual(
                    abs(-x / (1 + x) - center[0, 0]), err[0, 0] + 1e-14
                )

    def test_zero_on_singlet_and_neumann_bound(self):
        rng = np.random.default_rng(42)

        def z(*dims):
            return rng.normal(size=dims) + 1j * rng.normal(size=dims)

        g, k = z(5, 6, 6), rng.normal(size=(5, 6, 6))
        k += k.transpose(0, 2, 1)
        k[0] = 0
        src, detect = z(5, 6), z(5, 21, 6)
        b = pb.Block(k, g, src, detect)
        mid = -0.2
        half = 0.0001
        center, error = pb.disk(b, mid, half)
        for t in np.linspace(mid - half, mid + half, 101):
            x = np.linalg.solve(np.eye(6) + t * k @ g, k @ src[..., None])
            expected = -t * (detect @ x)[..., 0]
            self.assertTrue(np.all(abs(center - expected) <= error + 1e-12))
        self.assertEqual(np.linalg.norm(center[0]), 0.0)

    def test_real_detector(self):
        if not sw.LOCAL.is_dir():
            self.skipTest("Stored packets are needed")
        model = pb.Detector(sw.LOCAL)
        for idx in (2, 150, 269, 937):
            law = sw.LAWS[idx]
            block = model.block(law)
            for t in (-0.22, 0.0, 0.37):
                a, _err = pb.disk(block, t, 0)
                c = model.amplitudes(a)
                z, _ = sw.changes(model.packets, sw.kernels(law, 54.4), [t])
                full = model.detector.amplitudes(z)[0]
                np.testing.assert_allclose(full[model.ix, 1:], c, atol=2e-12, rtol=0)
            self.assertEqual(model.check(law)["open"], 0)
