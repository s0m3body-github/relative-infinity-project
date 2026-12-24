"""Independent checks of the time-dependent and displaced propagation."""

import unittest

import numpy as np
from scipy.linalg import expm
from scipy.special import gammaln

from gravity.quantum_exchange.triangle.full_controller.dynamics import Circuit, J, OMEGA
from .evolution import triangular, coherent, propagate, simulate
from .bounds import coherent_cutoff, circulation_overlap
from .single_link import single, poisson_width


class ControllerEvolution(unittest.TestCase):
    def test_old_matrix_at_both_packet_phases(self):
        c = Circuit(3)
        for kind in ("fixed", "locked"):
            p = simulate(
                3, 3, np.pi / 2, kind, False, np.array([0.0, 100.0, 200.0]), True
            )
            old = c.evolve(c.packet(np.pi / 2, kind), 2, 100)[::50, :3]
            np.testing.assert_allclose(p, old, rtol=0, atol=1e-9)

    def test_square_root_edges_and_schrodinger_picture(self):
        n = 3
        r, c, psi = triangular(n, 2, np.pi / 2, "locked", 1, 5, True)
        d = 25
        # Row 3,a=2,b=2 receives lowering on A from site 2,a=3,b=2.
        self.assertAlmostEqual(r[2 * d + 6, d + 11], 1)
        self.assertAlmostEqual(c[6, d + 1], np.sqrt(2 / 3))
        h = r.toarray()
        h[2 * d :, : 2 * d] += c.toarray()
        h[: 2 * d, 2 * d :] += c.toarray().T
        a, b = np.indices((5, 5))
        nums = np.r_[
            a.ravel() + b.ravel(), a.ravel() + b.ravel(), 1 + a.ravel() + b.ravel()
        ]
        h = J * h + OMEGA * np.diag(nums)
        t = 43.0
        p = abs((expm(-1j * t * h) @ psi).reshape(3, -1)) ** 2
        np.testing.assert_allclose(
            p.sum(axis=1), propagate((r, c, psi), [0, t])[-1], rtol=0, atol=1e-9
        )

    def test_phase_odd_resonant_current_and_full_onset(self):
        for n, w in ((3, 3), (12, 8)):
            for sign in (-1, 1):
                r, c, psi = triangular(
                    n, w, sign * np.pi / 2, "fixed", 0, n + w + 1, True
                )
                v = (r @ psi).reshape(3, -1)
                u = (r @ (r @ psi)).reshape(3, -1)
                cubic = np.vdot(v[2], u[2]).imag - np.vdot(v[1], u[1]).imag
                self.assertAlmostEqual(
                    cubic, 2 * sign * float(circulation_overlap(n, w)[0]), places=12
                )
                v[2] += c @ psi[: 2 * v.shape[1]]
                self.assertAlmostEqual(np.vdot(v[2], v[2]).real, 2 + 1 / n, places=12)

    def test_single_link_starts_on_the_high_site(self):
        n, w = 4, 2
        cap = 20
        m = np.arange(cap + 1)
        q = np.diag(np.sqrt(m[1:] / n), 1)
        x = J * (q + q.T)
        h = np.block([[OMEGA * np.diag(m + 1), x], [x, OMEGA * np.diag(m)]])
        t = 37.0
        high = expm(-1j * t * h)[: len(m), : len(m)]
        packet = np.maximum(w - abs(m - n), 0).astype(float)
        packet /= np.linalg.norm(packet)
        for k, target in (
            ("locked", np.linalg.norm(high @ packet) ** 2),
            ("fixed", np.sum(abs(high * packet) ** 2)),
        ):
            self.assertAlmostEqual(
                single(n, w, k, np.array([0.0, t]))[-1], target, places=10
            )
        self.assertLess(poisson_width(576), 576)

    def test_coherent_displacement_against_number_basis(self):
        n = 2
        phase = np.pi / 2
        r, c, _ = triangular(n, 1, phase, "locked", 0, 33, True)
        levels = np.arange(34)
        arm = np.exp(0.5 * (levels * np.log(n) - n - gammaln(levels + 1)))
        packet = np.outer(arm, arm * np.exp(-1j * phase * levels)).ravel()
        psi = np.r_[packet, np.zeros(2 * len(packet))]
        times = np.array([0, 20.0, 70.0])
        direct = propagate((r, c, psi), times)
        limit, bound = coherent_cutoff(n, 70)
        displaced = propagate(coherent(n, phase, limit), times)
        np.testing.assert_allclose(direct, displaced, rtol=0, atol=1e-8)
