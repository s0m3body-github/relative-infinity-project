"""Calibrate a stationary-pole search against the exact profiles before reading experiments."""
import unittest
import numpy as np
from . import scattering as s


class Stationary(unittest.TestCase):
    def test_exact_poles(self):
        for a in (.37,.6,.85):
            def potential(x):
                z = s.g.m.profile(np.array([x]),a,0.,0.)
                return z[0,0],z[1,0]
            key = s.transmission(potential,60,np.array([a-.01,a,a+.01]),2.e-10)
            self.assertLess(abs(key[1]),2.e-7)
            self.assertLess(key[0]*key[2],0.)

    def test_vacuum(self):
        a = np.array([.15,.70,1.3,1.6])
        empty = s.transmission(lambda t:(0.,0.),12,a,1.e-9)
        np.testing.assert_allclose(empty,1.)

    def test_phase(self):
        wave,_ = s.source("14/3")
        a = np.array([.23,.43,.85])
        raw = s.transmission(wave,24,a,1.e-9)
        rotated = s.transmission(lambda t:tuple(v*1j for v in wave(t)),24,a,1.e-9)
        np.testing.assert_allclose(raw,rotated,atol=2.e-8)
        other,_ = s.source("14/0")
        self.assertGreater(max(abs(raw-s.transmission(other,24,a,1.e-9))),.00001)
