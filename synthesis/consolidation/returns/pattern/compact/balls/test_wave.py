"""Acceptance checks use diagnostics declared before the characteristic runs."""
import unittest

from . import wave


class Transport(unittest.TestCase):
    def test_exact_field_and_charge(self):
        result = wave.trial(0, 40)
        self.assertLess(result["relative"], .005)
        self.assertLess(result["drift"], 1e-8)

    def test_no_intensity_channel_at_preparation(self):
        x = wave.np.arange(-640, 641)/40
        p = [abs(wave.packets(x, j))**2 for j in (13, 14, 15)]
        for q in p:
            self.assertLess(abs(p[0]-q).max(), 1e-12)
            self.assertAlmostEqual(q.sum()/20, 2.4, places=11)

    def test_equal_records_fail(self):
        self.assertFalse(wave.resolved([.1, .2], [.1, .2]))
        self.assertTrue(wave.resolved([.1, .2], [.1, .23]))
