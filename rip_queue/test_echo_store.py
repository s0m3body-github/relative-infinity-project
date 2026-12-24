"""Lossless storage, first arrival and an incoherent control on the same ports."""

import unittest

import numpy as np

from . import echo_store as es


class Storage(unittest.TestCase):
    def test_energy_and_first_return(self):
        for r in (0.0, 0.21, 0.82, 0.99):
            x = np.zeros(24576, complex)
            x[0] = 1.0
            out, stored = es.trace(x, r, 7, -1)
            self.assertAlmostEqual(stored[0], 1 - r * r)
            self.assertEqual(out[0], r)
            self.assertAlmostEqual(out[7], 1 - r * r)
            self.assertAlmostEqual(out[14], -r * (1 - r * r))
            np.testing.assert_array_equal(out[1:7], 0)
            np.testing.assert_allclose(
                np.cumsum(abs(out) ** 2) + stored, 1, atol=2e-13, rtol=0.0
            )
            for omega in (0.1, 1.4):
                z = -np.exp(7j * omega)
                self.assertAlmostEqual(abs(es.factor(z, r)), 1)
                self.assertAlmostEqual(
                    np.exp(1j * omega * np.arange(len(x))) @ out,
                    es.factor(z, r),
                    delta=2e-12,
                )
        for r in (-0.1, 1.1):
            with self.assertRaises(ValueError):
                es.factor(1j, r)

    def test_delay_and_dephasing(self):
        rng = np.random.default_rng(42)
        x = rng.normal(size=500) + 1j * rng.normal(size=500)
        out, stored = es.trace(x, 0.73, 3, 1)
        np.testing.assert_allclose(
            np.cumsum(abs(out) ** 2) + stored,
            np.cumsum(abs(x) ** 2),
            atol=2e-11,
            rtol=0.0,
        )
        phi = np.exp(2j * np.pi * np.arange(2048) / 2048)
        r = 0.947
        f = es.factor(phi, r)
        self.assertAlmostEqual(f.mean(), r)
        self.assertAlmostEqual(np.mean(abs(f - r) ** 2), 1 - r * r)
        self.assertAlmostEqual(es.factor(1, 1.0), 1)
        self.assertAlmostEqual(es.phase(es.HARTREE, es.C / 4, 4, 1), 2)
        with self.assertRaises(ValueError):
            es.phase(es.HARTREE, 3, 0.5, 1)

    def test_packet_projection(self):
        if not es.sw.LOCAL.is_dir():
            self.skipTest("Stored packet data needed")
        w = es.sw.ar.laws.load(es.sw.LOCAL, 34, 54.4)[5]
        for k in (0, 1, 20, len(es.SHAPES) - 1):
            p = es.project(w, es.SHAPES[k], 5)
            pressure = (p.conj() * w["start"]).sum(axis=1)
            np.testing.assert_allclose(
                pressure, (abs(p) ** 2).sum(axis=1), rtol=0.0, atol=1e-10
            )
            for phase in [-1, 1, 1j]:
                y = w["start"] + (phase - 1) * p
                np.testing.assert_allclose(
                    (abs(y) ** 2).sum(axis=1), 1.0, atol=1e-10, rtol=0.0
                )
