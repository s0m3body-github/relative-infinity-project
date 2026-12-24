"""Checks of the physical voltage scale, detector operators and trace registration."""
import unittest
import numpy as np


class VoltageTest(unittest.TestCase):
    def test_voltage(self):
        from .voltage import watts
        for voltage, power in [(24.3, -142.3),(13., -147.7),(26.,-141.7)]:
            self.assertAlmostEqual(10*np.log10(watts(voltage))+30, power, delta=.14)
        from . import microwave as m
        self.assertEqual(m.nominal()["observations"][0]["profiles"]["table"]["trace_columns"][1], "nV")

    def test_shifts(self):
        from .voltage import centres
        t = np.linspace(-3,3,6001)
        for mu in (.14,-.2):
            c = centres(t, 3*np.exp(-.5*((t-mu)/.48)**2), .48)
            for name in ("gaussian", "no_floor", "energy", "smooth_0.12"):
                self.assertAlmostEqual(c[name], 1000*mu, delta=.01)

    def test_registration(self):
        from .scan_input import inspect
        report = inspect()
        self.assertEqual([x["closest"] for x in report["checks"]],[37,23,0])
        for x in report["checks"]:
            self.assertLess(x["rms"],.012)
        for row in report["maps"]:
            self.assertEqual(row["rgb_gap"],0)
