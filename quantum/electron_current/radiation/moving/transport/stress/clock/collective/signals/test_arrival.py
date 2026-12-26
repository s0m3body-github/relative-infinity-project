"""An external clock sets the gates. The phase comes only from receiver populations."""
import unittest
import numpy as np
from . import arrival as a


class ShellSignal(unittest.TestCase):
    def test_arrival(self):
        for tau in a.RISES:
            gaps = np.array([0., .6, 1.8])
            np.testing.assert_array_equal(a.response(gaps, tau, 0., 20., 192), 0.)
            self.assertAlmostEqual(a.response(gaps, tau, 38.+tau, 64., 384)[0], 1.)
            self.assertAlmostEqual(a.response(gaps, tau, 22., 16.+tau, 384)[0], .5)
            self.assertAlmostEqual(a.response(gaps, tau, 38.+tau, 0., 384)[0], 1.)

    def test_physical_record(self):
        for phi in (.039, -.19, 1.13):
            first = a.measure(phi, .11, .13)
            second = a.measure(phi, .11, .13)
            self.assertEqual(first, second)
            self.assertAlmostEqual(a.read(first["bit"]), phi)
            self.assertAlmostEqual(first["bit"][0], a.measure(-phi, .11, .13)["bit"][0])
            self.assertLess(first["balance"], 1e-12)
            self.assertLess(first["number"], 1e-12)
            for control in ("blocked", "identity"):
                with self.assertRaises(ValueError):
                    a.read(a.measure(phi, .11, .13, control)["bit"])

    def test_switch_work(self):
        for tau in a.RISES:
            for gap in (0., .625, 1.71):
                work = a.work(gap, tau, 384)
                self.assertLess(abs(work["excess"]-work["spectral"]), work["tail"]+1e-11)
                self.assertGreater(work["excess"], -1e-11)
                self.assertLessEqual(work["excess"], work["bound"]+1e-11)
