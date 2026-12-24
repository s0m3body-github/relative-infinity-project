"""Cross-check the signed pair coordinates, graph closure, and exact loop certificates."""

from fractions import Fraction as Q
from math import pi
import unittest

import numpy as np
from scipy.linalg import expm, toeplitz

from simulator.local import rotation, exchange, phase_shift
from quantum.electron_current.hajduch_electron_current import ONE, norm
from .pair import Pair, receiver
from . import loop


class ClosureTests(unittest.TestCase):
    def test_two_preparations(self):
        for sign in (1, -1):
            q = Pair(Q(0), Q(-sign), Q(0))
            output = q.phase_at_b(Q(1, 4)).exchange(Q(1, 4)).population_b()
            self.assertEqual(output, (1 + sign) // 2)
            v = [ONE, (Q(sign), Q(0))]
            phase_shift(v, 1, Q(1, 4))
            exchange(v, 0, 1, Q(1, 4))
            self.assertLess(abs(output - norm(v[1]) / 2), Q(1, 10**18))

    def test_mixed_state_and_link_gauge(self):
        rho = np.array([[0.61, 0.21 - 0.30j], [0.21 + 0.30j, 0.39]])
        link = np.exp(0.373j)

        def axes(r, k):
            w = 2 * k * r[0, 1]
            return np.array([r[0, 0].real - r[1, 1].real, w.real, w.imag])

        old = axes(rho, link)
        u = np.diag(np.exp(1j * np.array([0.61, -0.42])))
        h = np.array([[0, link.conjugate()], [link, 0]])
        self.assertTrue(np.all(np.linalg.eigvalsh(rho) > 0))
        np.testing.assert_allclose(
            axes(u @ rho @ u.conj().T, (u @ h @ u.conj().T)[1, 0]), old
        )
        q = Pair(*(Q(str(v)) for v in old))
        for t, p in ((Q(3, 11), Q(-2, 7)), (Q(-2, 3), Q(7, 19))):
            prop = np.diag([1, np.exp(2j * pi * float(p))]) @ expm(
                -1j * pi * float(t) * h
            )
            rho = prop @ rho @ prop.conj().T
            q = q.exchange(t, 36).phase_at_b(p, 36)
            np.testing.assert_allclose(
                axes(rho, link), list(map(float, q)), rtol=0, atol=1e-10
            )
            self.assertAlmostEqual(np.trace(h @ rho).real, float(q.x), places=9)

    def test_distant_coherence(self):
        h = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
        u = expm(-1j * pi * h / (2 * np.sqrt(2)))
        for s in (-1, 1):
            v = np.array([1, 0, s]) / np.sqrt(2)
            self.assertEqual((v[0] * v[1], v[1] * v[2]), (0, 0))
            self.assertAlmostEqual(abs((u @ v)[1]) ** 2, (1 + s) / 2)

    def test_nonpositive_record_cut_and_erasure(self):
        matrix = np.array([[1, 1, 0], [1, 1, 1], [0, 1, 1]])
        self.assertEqual(round(np.linalg.det(matrix)), -1)
        self.assertEqual(receiver(Q(1, 7), erase=True), Q(1, 2))

    def test_open_edges_and_arbitrary_flux(self):
        for width in (1, 2, 5):
            n = 6 * width + 2
            adj = np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)
            detector = np.diag([(-1, 0, 1)[j % 3] for j in range(n)])
            direct = detector.copy().astype(int)
            bands = {0: np.asarray(np.diag(direct), dtype=object)}
            for k in range(10):
                for d, b in bands.items():
                    np.testing.assert_array_equal(b, np.diag(direct, d))
                direct = adj.astype(int) @ direct - direct @ adj.astype(int)
                bands = loop.next_bands(bands, k, n)
            p = loop.polynomials(width, 42)
            amps = np.asarray(loop.packet(width, 0)[0])
            for phi in (-0.71, 1.3, 2.19):
                state = (
                    amps * np.exp(1j * phi * (np.arange(n) // 3)) / np.linalg.norm(amps)
                )
                u = expm(-0.7j * adj) @ state
                y = sum(
                    (np.sin(j * phi) if j % 2 else np.cos(j * phi))
                    * sum(float(c) * 0.7**k for k, c in enumerate(z))
                    for j, z in enumerate(p)
                )
                self.assertLess(abs(y - np.vdot(u, detector @ u)), 1e-12)

    def test_sharp_positive_cutoff(self):
        p = loop.polynomials()
        xmax = Q(4, 5) * loop.pi_interval(50)[1]
        b = loop.bernstein(p, xmax)
        self.assertTrue(loop.optimality_certificate(p, 144, Q(1, 1000)))
        self.assertFalse(loop.optimality_certificate(p, 145, Q(1, 1000)))
        w = loop.sine_taper(145, len(p))
        self.assertLess(loop.all_phase_bound(b, w, xmax), Q(1, 1000))
        x, dx = loop.argument(200)
        tail = abs(sum(loop.terms_at(p, x, 1)[5:]))
        self.assertGreater(tail - 10 * (loop.remainder(x, 48) + 4 * dx), Q(1, 1000))
        # Independent floating Rayleigh calculation over all common kernel phases.
        odd = [float(a) if j % 2 else 0 for j, a in enumerate(loop.terms_at(p, x, 1))]
        for L, should_pass in ((144, False), (145, True)):
            a = toeplitz(np.r_[odd, np.zeros(L + 1 - len(odd))]) / 2
            self.assertEqual(np.linalg.eigvalsh(a)[0] - sum(odd) < 0.001, should_pass)


if __name__ == "__main__":
    unittest.main()
