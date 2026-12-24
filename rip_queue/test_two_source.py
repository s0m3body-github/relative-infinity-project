"""Reciprocal two-source collision and the independent detector replay."""

import unittest
import numpy as np
from . import two_source as ts, packet_study as st


class Sources(unittest.TestCase):
    def setUp(self):
        gen = np.random.default_rng(108)
        u = np.linalg.qr(gen.normal(size=(6, 6)) + 1j * gen.normal(size=(6, 6)))[0]
        self.s = u @ u.T
        self.o = 1j * u @ gen.normal(size=(6, 2))
        self.phase = np.array([0.24, 2.1])
        self.b = self.s[:, 0]

    def test_scattering_symmetry_and_norm(self):
        y = ts.direct(self.s, self.o, self.phase, 4.0)
        np.testing.assert_allclose(y, y.T, atol=2e-14, rtol=0.0)
        np.testing.assert_allclose(y.conj().T @ y, np.eye(6), atol=2e-14, rtol=0.0)
        np.testing.assert_allclose(
            ts.direct(self.b, self.o[:, ::-1], self.phase[::-1], 4.0),
            y[:, 0],
            atol=2e-14,
        )
        np.testing.assert_array_equal(
            ts.direct(self.b, self.o, self.phase, 0.0), self.b
        )

    def test_single_source_reduces_to_predecessor(self):
        o = self.o.copy()
        o[:, 1] = 0
        y = ts.direct(self.b, o, self.phase, 7.0)
        expected = st.donor.projector(o[:, 0], self.phase[0], 7.0) @ self.b
        np.testing.assert_allclose(y, expected, rtol=0.0, atol=1.0e-14)

    def test_coordinates_and_exact_resonance(self):
        a = np.vstack((np.eye(6, dtype=complex), np.zeros(6)))
        a[1, 1] = 0.6j
        a[-1, 1] = -0.8
        for phase in (self.phase, np.zeros(2), np.array([0.0, 0.4])):
            y = ts.direct(self.b, self.o, phase, 1.0e-12)
            np.testing.assert_allclose(
                ts.direct(a @ self.b, a @ self.o, phase, 1.0e-12), a @ y, atol=2.0e-14
            )
            self.assertAlmostEqual(np.linalg.norm(y), 1.0)
        self.assertAlmostEqual(
            np.linalg.norm(
                self.o.conj().T @ (ts.direct(self.b, self.o, np.zeros(2), 1.0) + self.b)
            ),
            0.0,
        )

    def test_batched_overlapping_modes(self):
        for n, e in [(34, 54.4), (36, 100.0), (12, 16.5)]:
            p = st.p.fa.pool.pb.packets(st.h.LIVE, st.h.EXTRA, n, e, st.p.fa.pool.WIDE)
            p = {j: p[j] for j in (1, 5, 16)}
            bank = ts.Bank(p, [2, 732, 1510])
            laws = np.arange(len(ts.LAWS))
            rates = np.geomspace(2.0**-16, 2.0**8, len(laws))
            delta = bank.change(laws % 3, laws, rates)
            for i, k in enumerate(laws):
                d, _ = ts.scatter(p, bank.ids[i % 3], k, rates[i])
                np.testing.assert_allclose(
                    np.concatenate([v[0, :, 1:] for v in d.values()], axis=-1),
                    delta[i],
                    rtol=0.0,
                    atol=5.0e-11,
                )
                np.testing.assert_allclose(
                    np.stack([v[0, :, 0] for v in d.values()], axis=-1),
                    bank.ground[i],
                    rtol=0.0,
                    atol=5.0e-11,
                )
