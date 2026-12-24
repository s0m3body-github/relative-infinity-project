"""Coherent and randomized detectors including the integrated normalization."""

import unittest

import numpy as np

from . import echo_search as search
from . import echo_store as es


class Search(unittest.TestCase):
    def setUp(self):
        if not es.sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")

    def test_exact_angular_and_training(self):
        for e in (54.4, 100, 50, 54):
            d = search.Detector(es.sw.LOCAL, None, 34, e)
            profile = d.profile(es.SHAPES[19])
            phases = np.array([1.0, -1.0, 1j, -1j])
            amp = np.broadcast_to(phases[:, None, None], (4, *profile.activity.shape))
            y = profile.counts(amp)
            for i, z in enumerate(phases):
                delta = {j: (z - 1) * p[None] for j, p in profile.p.items()}
                target = es.sw.ar.laws.Detector(34, e, d.packets).predict(delta)
                np.testing.assert_allclose(
                    y[i, :, 0] / y[i, :, 1], target[: len(y[i])], atol=2e-10, rtol=0.0
                )
            # A common phase in each spin gives a first harmonic in *counts*.
            phi = np.exp(0.79j)
            pred = (
                y.mean(axis=0)
                + (y[0] - y[1]) * phi.real / 2
                + (y[2] - y[3]) * phi.imag / 2
            )
            np.testing.assert_allclose(
                profile.counts(amp[:1] * phi)[0], pred, atol=2e-11, rtol=0.0
            )

    def test_phase_erasure(self):
        d = search.Detector(es.sw.LOCAL, None, 34, 54.4)
        prof = d.profile(es.SHAPES[1])
        r = np.linspace(0, 0.92, prof.activity.size).reshape(1, *prof.activity.shape)
        # Exact two-point quadrature for each random phase with mean r.
        phases = np.exp(
            2j
            * np.pi
            * np.arange(32)[:, None, None]
            * np.arange(1, 11)[None, :, None]
            / 32
        )
        # Use orthogonal +/- signs to cover independent return directions.
        from scipy.linalg import hadamard

        u = hadamard(32)[:, 1:11, None]
        self.assertEqual(phases.shape, u.shape)
        full = prof.counts(r + 1j * np.sqrt(1 - r * r) * u)
        pooled = prof.counts(r, erase=True)[0]
        np.testing.assert_allclose(full.mean(axis=0), pooled, atol=2e-11, rtol=0.0)
        np.testing.assert_allclose(
            pooled[-1], full.mean(axis=0)[-1], atol=2e-11, rtol=0.0
        )
