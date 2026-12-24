"""Lossless storage, stationary limit, derivative and finite-pulse accounting."""

import unittest
import numpy as np
from . import causal_port as cp


class Port(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(411)
        self.o = rng.normal(size=(8, 2)) + 1j * rng.normal(size=(8, 2))
        self.b = self.o[:, 0] / np.linalg.norm(self.o[:, 0])
        self.phi = np.array([0.032, 2.1])

    def test_lossless_and_original_limit(self):
        for active in (1, 2):
            for rate in (0.003, 1.5, 50):
                q = cp.port(self.b, self.o, self.phi, rate, active)
                f = np.r_[self.b, np.zeros(active)]
                np.testing.assert_allclose(
                    q.unitary.conj().T @ q.unitary, np.eye(len(f)), atol=2e-13
                )
                np.testing.assert_allclose(
                    q.stationary(),
                    cp.ts.direct(self.b, self.o, self.phi, rate),
                    atol=1e-12,
                )
                eps = 2.0e-6

                def y(x):
                    p = self.phi.copy()
                    p[:active] += x / 2
                    return cp.ts.direct(self.b, self.o, p, rate)

                derivative = np.vdot(y(0), (y(eps) - y(-eps)) / (2 * eps)).imag
                self.assertAlmostEqual(
                    derivative, q.dwell(), delta=1e-6 * max(1.0, q.dwell())
                )

    def test_at_the_pole(self):
        q = cp.port(self.b, self.o[:, :1], [0.0], 0.001, 1)
        np.testing.assert_allclose(q.stationary(), -self.b, rtol=0.0, atol=2e-12)
        power = np.linalg.norm(self.o[:, 0]) ** 2
        self.assertAlmostEqual(q.dwell(), 1 + 16 / (0.001 * power), places=7)

    def test_finite_supply_and_late_record(self):
        q = cp.port(self.b, self.o, self.phi, 0.31, 2)
        for N in (1, 9, 154):
            state = np.zeros(2, dtype=complex)
            history = []
            for j in range(N + 1200):
                history.append(np.r_[int(j < N), state])
                state = q.A @ state + int(j < N) * q.f
            g, detail = cp.record(q.A, q.f, N)
            direct = np.array(history).T
            np.testing.assert_allclose(g, direct @ direct.conj().T / N, atol=2e-12)
            self.assertAlmostEqual(
                detail["stored"], np.linalg.norm(history[N][1:]) ** 2 / N, places=11
            )
            y = np.column_stack([q.prompt, q.C])
            self.assertAlmostEqual(np.trace(y @ g @ y.conj().T).real, 1.0, places=11)

    def test_fractional_duration(self):
        q = cp.port(self.b, self.o, self.phi, 0.3, 1)
        g, s = cp.record(q.A, q.f, 4.25)
        np.testing.assert_allclose(
            4.25 * g,
            3 * cp.record(q.A, q.f, 4)[0] + 1.25 * cp.record(q.A, q.f, 5)[0],
            atol=1.0e-12,
        )
        self.assertGreater(s["stored"], 0.0)
