"""Conservation and evolution checks independent of a measured decay."""
import unittest
import numpy as np
from math import tau, sqrt
from . import evolve as m, law


class Evolution(unittest.TestCase):
    def test_expanded_cartesian_stress(self):
        for x,y,a,b in ((1.2,-.3,1.1,.2),(-.6,.7,-.3,1.),(.39,0.,0.,2.)):
            u = m.source(complex(x,y),complex(a,b))
            j = law.jets(np.array([x,y]),np.array([a,b]))[5]
            self.assertAlmostEqual(abs(u[0]-complex(*j[:2])),0,delta=2.e-10)
            self.assertAlmostEqual(u[1],j[2]/sqrt(3),delta=2.e-10)

    def test_retarded_interpolation_uses_completed_samples(self):
        for f in (0.,.25,.5,.75,1.):
            for power in range(4):
                points = [(1j*t**power, t**power) for t in (-1,0,1,2)]
                a,b = m.read(points,f)
                self.assertAlmostEqual(abs(a-1j*f**power),0)
                self.assertAlmostEqual(b,f**power)

    def test_closed_variation(self):
        for e,k in ((.6,"direct"),(.6,"stored"),(.3,"inertial"),(0.,"stored")):
            z = m.advance(e,.025,k,32)
            row = law.evaluate(e,.025,k,4096)
            W,J,_ = law.reference(e)
            self.assertAlmostEqual(z["energy"]/(-tau*W),row["work_ratio"],delta=2.e-7)
            self.assertAlmostEqual(z["angular"]/(-tau*J),row["torque_ratio"],delta=2.e-7)
            self.assertAlmostEqual(z["ex"]/tau,row["de_vector"],delta=3.e-6)
            self.assertAlmostEqual(z["ey"]/tau,row["de_y"],delta=3.e-6)
        with self.assertRaises(ValueError):
            m.advance(.4,.1,"stored",1)
