"""Tracking checks in the astronomy environment."""

import unittest

import numpy as np

from . import tracking
from .ranges import C, GM, load


class TrackingTests(unittest.TestCase):
    def test_solar_acceleration_reduces_to_test_particle_law(self):
        x, v = np.array([4.7e7, 0, 0]), np.array([10., 50., 0.])
        mu, r = GM[10], np.linalg.norm(x)
        newton = -mu*x/r**3
        for beta in (1, 1.5):
            expected = newton + mu/r**3/C**2 * (
                ((2*beta+2)*mu/r - v@v)*x + 4*(x@v)*v)
            actual, _ = tracking.point_mass(x, v, np.zeros((1, 3)), np.zeros((1, 3)),
                                           np.zeros((1, 3)), np.zeros(1), np.array([mu]), beta)
            np.testing.assert_allclose(actual, expected, rtol=2e-15, atol=1e-22)

    def test_observation_partition_and_cable_calibration(self):
        data = load()
        self.assertEqual(len(data.labels), 813)
        self.assertEqual(sum(t >= tracking.SPLIT for t in data.labels), 220)
        self.assertEqual(sum(s in (24, 25, 26) for s in data.receive), 370)
