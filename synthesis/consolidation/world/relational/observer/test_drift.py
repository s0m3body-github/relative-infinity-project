"""Check the phase sign, force and independent continuous-time balance."""
from math import cos,pi,sin
import unittest
import numpy as np
from . import drift


class Detuning(unittest.TestCase):
    def test_incoming_overlap_and_kick(self):
        # C,S,J defined as blank relative to recipient. r=x_blank-x_ref.
        q = [-.25,1.,0.,1.2,1.6]
        delta = .001
        v,force,c,s,j = drift.relative(0.,q,delta)
        self.assertLess(force,0.)
        self.assertAlmostEqual(q[2]*c+q[3]*s+q[4]*j,0.)
        grad = -pi/2*sin(pi*q[0])
        w = cos(pi*q[0]/2)**2
        self.assertAlmostEqual(2*q[1]*force-delta*c/2+pi/2*(grad*v*q[4]+w*j),0.)

    def test_clock_and_nominal_limit(self):
        for n in (1,9):
            pure = drift.encounter(n,0.,114.)
            self.assertAlmostEqual(pure["norm"],1-cos(pi*n/9-pi/45),places=9)
            self.assertAlmostEqual(pure["p"],1.)

    def test_isolated_detuning(self):
        y = np.array([3.,1.,0.,1.2,1.6])
        v,p,c,s,j = drift.relative(0.,y,.1)
        self.assertAlmostEqual(s,.16)
        self.assertAlmostEqual(j,-.12)
        self.assertEqual(p,0.)
