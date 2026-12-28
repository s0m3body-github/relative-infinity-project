"""Prediction and causal support before advancing the nonlinear clock."""
import math
import unittest
import numpy as np

from simulator.present.field import advance, profile, reference, weak, evolve


class MovingField(unittest.TestCase):
    def test_scales(self):
        for v in (-.6, .6):
            r = reference(v, 1., .4)
            self.assertAlmostEqual(r["rate"], .8)
            self.assertAlmostEqual(r["width"], .8*reference(0., 1., .4)["width"])
            self.assertAlmostEqual(r["round"], 1.)
            self.assertLess(reference(v, .9, .4)["round"], 1.)
        self.assertRaises(ValueError, reference, .9, .9, .4)
        self.assertRaises(ValueError, reference, 0., 1., .5)

    def test_prepared_edges(self):
        v, u, a = .6, .9, .3
        r = reference(v, u, a)
        x = np.array([-.5, 0., .5])*r["width"]+2*v
        wave = profile(x, 2., v, u, a)
        self.assertAlmostEqual(abs(wave[0])**2, abs(wave[1])**2/2)
        self.assertAlmostEqual(abs(wave[0]), abs(wave[2]))

    def test_stencil(self):
        z = np.zeros(13, dtype=complex)
        q = z.copy()
        q[5] = .25
        self.assertEqual(list(np.nonzero(advance(z, q, .125, 1.))[0]), [4, 6])
        self.assertEqual(list(np.nonzero(advance(z, q, .125, .9))[0]), [4, 5, 6])
        self.assertLess(weak(16, 1.)["error"], 1e-10)

    def test_optical_return(self):
        r = evolve(16, .6, 1., .4)
        self.assertTrue(0 < r["turn"] < r["arrival"] < 24)
        self.assertLess(abs(r["round"]-1), .03)
        self.assertLess(abs(r["rate"]-.8), .03)
        self.assertTrue(-math.pi <= r["probe"]["phase"] <= math.pi)
