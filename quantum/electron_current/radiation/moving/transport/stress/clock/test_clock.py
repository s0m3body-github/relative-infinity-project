"""Coherence, preparation and transfer into a separate state are different claims."""
import unittest
from math import pi
import numpy as np
from .beat import Pair, readout
from .poles import stationary


class ClockTest(unittest.TestCase):
    def test_full_generator(self):
        clock = Pair(128, .5, .01)
        self.assertGreater(clock.visibility, .999)
        wave = clock.evolve(clock.coherent(), np.array([0., pi/clock.gap]))
        self.assertLess(clock.population(wave)[1], .0001)
        self.assertEqual(len(wave), 2*(128+1))

    def test_reference_and_zero(self):
        self.assertAlmostEqual(stationary(.01)["visibility"], .999963139189, delta=1e-10)
        pair = Pair(128, .5, 0)
        wave = pair.evolve(pair.coherent(), np.array([0., 500., 2000.]))
        np.testing.assert_allclose(pair.population(wave), 1., atol=1e-9)

    def test_exposure(self):
        pair = Pair(128, .5, .01)
        a = readout(pair, 1., pi/2)
        self.assertGreater(a["range"], .98)
        self.assertLess(a["balance"], 1e-8)
        self.assertGreater(a["disturbance"], .1)
        self.assertLess(readout(pair, 1., 0.)["range"], 1e-9)
