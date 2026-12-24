import math
import unittest
from . import modes as m


class ReturnedModes(unittest.TestCase):
    def test_quadrants_and_long_delays(self):
        for x in (-51450.75, -math.pi, -1.7, -0.1, 0.0, 0.9, 1.8, 2.4, 5.0, 41837.125):
            a, b = m.phasor(m.I(m.F(x)))
            for z, t in ((a, math.cos(x)), (b, math.sin(x))):
                self.assertLessEqual(float(z.low) - 1.0e-14, t)
                self.assertGreaterEqual(float(z.high) + 1.0e-14, t)

    def test_zero_discrepancy(self):
        v = m.panel(m.I(0, 1), [(m.I(1), m.I(0))], m.I(0), m.I(0))
        self.assertLess(v, 1000)

    def test_full_box_order_and_scale(self):
        self.assertTrue(0 < m.FMAX.low < m.FMAX.high < 1)
        for key in m.ROLES:
            self.assertTrue(0 < m.frequency(key).low < m.frequency(key).high)
