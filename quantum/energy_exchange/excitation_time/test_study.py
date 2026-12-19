"""Freeze two independent readings, the sign test and the finite exchange identities."""

import unittest
import numpy as np
from . import study


class ExcitationTest(unittest.TestCase):
    def test_graph_against_quoted_endpoints(self):
        panels = study.panels()
        self.assertEqual(list(panels), list("abcdefg"))
        for key, ratio, error in (("b", .54, .28), ("g", -.82, .31)):
            p = panels[key]
            self.assertAlmostEqual(p.ratio, ratio, delta=.0051)
            self.assertAlmostEqual(p.error, error, delta=.0051)
        self.assertAlmostEqual(panels["b"].reference, .45, delta=.0051)
        for key, p in panels.items():
            self.assertEqual(len(p.t), 36)
            self.assertTrue(np.all(p.sem > 0))
            # Methods quotes the common shift to the nearest ns. Preserve
            # its fractional part inferred from the plotted abscissae.
            self.assertAlmostEqual(p.t[0], -252, delta=.5)
            np.testing.assert_allclose(np.diff(p.t), 16, atol=.02)
            np.testing.assert_allclose(p.t, panels["a"].t, atol=.02)
            self.assertLess(abs(p.pulse - p.rms), .51)
        for key in "ef":
            p = panels[key]
            self.assertLess(p.ratio + p.error, p.reference)
        self.assertLess(panels["e"].ratio + 5 * panels["e"].error, 0)
        self.assertLess(panels["g"].ratio + 2 * panels["g"].error, 0)

    def test_forward_memory_and_selected_sign(self):
        for key, sign in (("b", 1), ("g", -1)):
            p = study.panels()[key]
            result = study.exchange(p.pulse, p.od, 64, .5)
            self.assertGreater(result.transmission, 0)
            self.assertLess(result.transmission, 1)
            self.assertGreaterEqual(result.population.min(), 0)
            self.assertLess(abs(result.balance), 1e-10)
            self.assertAlmostEqual(result.delay, result.weak.sum() * .5, delta=1e-7)
            self.assertGreater(sign * study.ratio(result, p.window), .2)

    def test_direct_single_cell_perturbation(self):
        # Independent time-domain impulse recursion, no adjoint or Fourier transform.
        dt = 1.
        out = study.exchange(18, 1, 1, dt)
        x = np.exp(-(out.t / 36) ** 2)
        x /= np.linalg.norm(x)
        r, d = .5, np.exp(-dt / 52)
        l = np.sqrt(1 - d*d)

        def transmit(phase):
            a = 0j
            y = []
            for t, u in zip(out.t, x):
                if t == 0:
                    a *= np.exp(1j * phase)
                y.append((1-r*r*(1-d))*u - r*l*a)
                a = d*a + l*r*u
            return np.array(y)

        y = transmit(0)
        derivative = transmit(1e-6).imag / 1e-6
        self.assertAlmostEqual(np.vdot(y, derivative).real / np.vdot(y, y).real,
                               out.weak[out.t == 0].item(), delta=1e-10)
