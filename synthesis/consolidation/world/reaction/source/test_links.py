"""Tests fixed before the mode response."""
from fractions import Fraction as F
import unittest
import numpy as np
from . import links as m


class ReturnedTensor(unittest.TestCase):
    def test_longitudinal_control(self):
        for kind in m.KINDS:
            q = m.spectrum(kind,32)
            x = q["ratio"][16,0,0]
            self.assertAlmostEqual(x,{"centre":0.,"mixed":F(29,30)**2/F(14,15),
                                      "common":1.}[kind],places=11)
            self.assertTrue(q["lam"].max() < 6*32**2)
            if kind=="common":
                self.assertLess(float(np.max(abs(q["ratio"].flat[1:]-1))),2.e-14)
            if kind=="centre":
                self.assertLess(float(q["ratio"].max()),1+2.e-14)
            if kind=="mixed":
                self.assertGreater(float(q["ratio"].max()),1.01)

    def test_wave_projection_and_spherical_null(self):
        for kind in m.KINDS:
            r = m.radiate(kind,64,4,.5)
            if kind=="common":
                self.assertLess(abs(r["trace"]),1.e-12)
                self.assertLess(r["max_difference"],2.e-12)
                self.assertLess(r["undefined"],1.e-14)
            else:
                self.assertGreater(abs(r["trace"]),1.e-5)
                self.assertGreater(r["max_difference"],1.e-5)
                self.assertEqual(r["trace"]>0,kind=="mixed")

    def test_stress_is_conserved(self):
        for kind in m.KINDS:
            c = m.conserve(kind)
            self.assertLess(c["residual"],2.e-12)
            self.assertGreater(c["omitted"],.01)
            self.assertGreater(c["misplaced"],.01)
            self.assertLess(c["square_error"] if kind=="common" else 0.,1.e-12)

    def test_real_space(self):
        weights = m.stencil()
        self.assertEqual(sum(weights.values()),0)
        self.assertEqual(sum(d[0]**2*z for d,z in weights.items()),2)
        self.assertEqual(sum(d[0]**4*z for d,z in weights.items()),
                         3*sum((d[0]*d[1])**2*z for d,z in weights.items()))
        self.assertEqual(max(max(map(abs,d)) for d in weights),3)
        for d,w in weights.items():
            self.assertEqual(w,weights[tuple(-x for x in d)])
