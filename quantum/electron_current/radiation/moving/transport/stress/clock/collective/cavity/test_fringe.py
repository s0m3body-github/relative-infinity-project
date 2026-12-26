"""An internal reference can make two readouts of one field disagree."""
import unittest
import numpy as np
from . import fringe as f


class Mixer(unittest.TestCase):
    def test_integral(self):
        for rate in (4, 8):
            w = np.array([0., .05, .6, 4., 7., 169., 1234.])
            t = np.arange(rate*2+1)/rate
            for n in range(4):
                signal = (t**n)[:, None]
                h = np.ones((len(w), 1))
                got = f.convolve(signal, rate, w, h)[2]
                expected = -1j*2**(n+1)*f.moments(w*2)[n]
                np.testing.assert_allclose(got, expected, atol=1e-10)
            exact = -1j*2*np.exp(-1j*w)*np.sinc(w/np.pi)
            np.testing.assert_allclose(-2j*f.moments(2*w)[0], exact, atol=1e-13)

    def test_matched_gate(self):
        for kind in ("local", "internal"):
            modes = f.system(kind, 2, "medium")
            lower, upper = [wave["u"][:, 0] for wave in modes]
            gate = f.axis(modes)
            np.testing.assert_allclose(f.reflect(upper, gate), lower, atol=1e-10)
            self.assertLess(max(v["derivative"] for v in modes), 1e-6)
            a = f.control(modes, kind, 2, "medium")
            self.assertLess(a["matched"], 1e-5)
            self.assertLess(a["multiplier"], 1e-5)
            self.assertGreater(a["ordinary"], 1e-5)
            self.assertFalse(a["flags"])

    def test_inactive(self):
        for setting in ("blank", "identity"):
            bits = f.record(1.+0j, -.1j, .7, setting)
            self.assertAlmostEqual(np.ptp(bits[0]), 0.)
            with self.assertRaises(ValueError):
                f.phase(bits)
