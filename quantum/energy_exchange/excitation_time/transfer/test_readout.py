"""Forward pulse and observer regressions for the power scan."""
import unittest
import numpy as np


class ReadoutTest(unittest.TestCase):
    def test_known_shift(self):
        from .readout import readout
        t = np.linspace(-7, 7, 7001)
        for delay in (-.175, .125):
            packet = np.exp(-.5*(t-delay)**2)
            result = readout(t, packet)
            for key in ("peak", "centroid", "gaussian"):
                self.assertAlmostEqual(result[key], delay*1000, places=4)
            self.assertEqual(len(result["lobes_ns"]), 1)

    def test_reported_power_pair(self):
        from .readout import predict
        for p, expected in ((-152.1,267.808), (-138.1,-115.182)):
            row = predict(p, .001)
            self.assertAlmostEqual(row["density"]["peak"], expected, delta=.02)
            self.assertLess(row["crosscheck_ns"], .002)
