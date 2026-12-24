"""Separate indefinite ringing, zero-area susceptibility and quadratic offsets."""
import unittest
from . import closed_pulse as m
import numpy as np


class Pulse(unittest.TestCase):
    def test_linear_return(self):
        t = np.linspace(0.,2*np.pi,2049)
        def x(b):
            return 5*t-b*np.sin(t)+b*b*t
        odd,even = m.parity(x(.1),x(-.1),x(0.))
        self.assertAlmostEqual(odd[-1],0.,places=12)
        self.assertAlmostEqual(even[-1],.01*t[-1],places=12)
        self.assertGreater(abs(odd).max(),.099)

    def test_endpoint_is_insufficient(self):
        waves = np.sin(np.arange(2049)*np.pi/8)
        row = m.window(waves,2048)
        self.assertAlmostEqual(row["end"],0.,places=10)
        self.assertGreater(row["phase_span"],1.99)
        self.assertGreater(row["rate_rms"],.1)

    def test_quadratic_separation(self):
        t = np.arange(2049)/2048
        self.assertLess(np.max(abs(m.linear(t*.2+.2**3,t*.1+.1**3)-.2*t)),1.e-14)
