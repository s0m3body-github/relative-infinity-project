"""Signs, energy, signal definition and the reciprocal time step."""
import unittest
from . import field_fall as f
import numpy as np


class Fall(unittest.TestCase):
    def test_return(self):
        for version in ("one","full","omit"):
            p,x,z,h,v,_ = f.prepare("X",version,16,4,8,1)
            original = [a.copy() for a in (z,h,v)]
            f.advance(p,z,h,v,8,4)
            self.assertGreater(float(abs(v).max()),0.)
            f.advance(p,z,h,v,8,-4)
            for a,b in zip((z,h,v),original):
                self.assertLess(float(abs(a-b).max()),2.e-12)

    def test_sensor(self):
        p,x,z,h,v,norm = f.prepare("Y","full",16,4,8,-1)
        self.assertAlmostEqual(f.mark(z[0],8),0.,delta=1.e-10)
        values = f.observe(p,x,z,h,v,8,64)
        self.assertLess(values["force"],0.)
        self.assertAlmostEqual(values["total"],0.,delta=1.e-10)
        self.assertAlmostEqual(values["E"],norm["probe"]["E"]+norm["source"]["E"],delta=.02)

    def test_radar(self):
        t = np.arange(257)/4
        x = .00002*t*t
        readings = f.radar(t,x,np.ones_like(t))
        acc = f.acceleration(*readings)
        self.assertAlmostEqual(acc,.00004,delta=1.e-10)

    def test_b_source(self):
        p,x,z,h,v,_ = f.prepare("X","full",16,4,8,0)
        z *= 0.
        h[1] = 0.
        f.advance(p,z,h,v,8,1)
        self.assertLess(float(v[1].mean()),0.)
        p.power = 0
        h[1],v[1] = 0.,0.
        f.advance(p,z,h,v,8,1)
        self.assertEqual(float(abs(v[1]).max()),0.)
