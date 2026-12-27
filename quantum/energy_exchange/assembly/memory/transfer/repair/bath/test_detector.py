"""Entanglement criterion uses the measured mixture and no launch record."""
from unittest import TestCase
import numpy as np
from . import detector as d


class Detector(TestCase):
    def test_pointers(self):
        for state, target in ((d.p.state(0, 0, 1), [1., 1., 1.]),
                              (np.eye(4)/4, [0., 0., 0.]),
                              (d.p.state(0, 0, 0), [0., 0., 0.])):
            self.assertTrue(np.allclose(d.measure(state)["means"], target))

    def test_blind(self):
        rho = d.histogram(43)
        self.assertGreater(d.measure(rho)["total"], 1.)
        self.assertLessEqual(d.measure(d.fade(rho, 0., 1.))["total"], 1.+1e-12)
        self.assertLessEqual(d.measure(d.histogram(34))["total"], 1.+1e-12)

    def test_empty(self):
        r = d.integrate(34, -d.pi, 0.)
        self.assertAlmostEqual(r["return_all"], 1.)
        self.assertAlmostEqual(r["raw"]["total"], 0.)
