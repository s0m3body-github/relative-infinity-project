import unittest

import numpy as np
from . import walk as w


class WalkMemory(unittest.TestCase):
    def test_microsteps(self):
        a = w.start(3, np.array([.03, .4]), 12, (1, 1j))
        for k in (1, 8):
            b = w.pulse(a, np.pi/4, k, 12)
            c = w.pulse(b, -np.pi/4, k, 12)
            np.testing.assert_array_equal(a[:, :, 2:], c[:, :, 2:])
            np.testing.assert_allclose(a[:, :, 0], c[:, :, 0], atol=2.e-14)
            np.testing.assert_allclose(w.hist(b, 12)[:, :, 0].sum(axis=1), 1., atol=2.e-14)

    def test_karski(self):
        a = w.karski(12, 1, np.array([0., .311]), "ideal", 41)
        b = w.reference("ideal")
        for key in ("1D", "1E", "4B", *w.s.PANELS, "width24"):
            np.testing.assert_allclose(a[key][0, :, 0], b[key], atol=2.e-14)
            np.testing.assert_allclose(a[key][1, :, 0], b[key], atol=2.e-14)
        # Exact reversal is still a failure for the measured inverse histogram.
        np.testing.assert_array_equal(a["4B"][:, :, 2:][:, :6], 0.)
        np.testing.assert_array_equal(a["4B"][:, :, 2:][:, 7:], 0.)

    def test_temporal(self):
        phase = np.array([.102, .411])
        for angle in (0., np.pi/3, np.pi/2):
            k, _ = w.robens(12, 1, phase, angle)
            np.testing.assert_allclose(k[:, 0], 1+.5*np.sin(angle)**4, atol=1.e-13)
        with self.assertRaises(ValueError):
            w.reduce([])
