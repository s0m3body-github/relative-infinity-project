"""The fixed detector reads a preparation-dependent phase."""
import unittest
import numpy as np
from . import switch as s


class Switching(unittest.TestCase):
    def test_transform(self):
        for label in ("linear", "cosine"):
            self.assertLess(s.integrate(label), 1e-10)
            self.assertAlmostEqual(abs(s.window(label, 0.)-1), 0.)
        self.assertAlmostEqual(abs(s.window("cosine", np.pi)+1j*np.pi/4), 0.)

    def test_excited_modes(self):
        row = s.measure("lapse", "mid", 96, 4)
        self.assertAlmostEqual(row["sudden"], row["earlier"], delta=1e-7)
        self.assertGreater(abs(row["bias"]), 1e-5)
        self.assertLess(row["cosine"][-1]["bound"], 1e-5)
        self.assertLess(abs(row["cosine"][-1]["bias"]), row["cosine"][-1]["bound"])
