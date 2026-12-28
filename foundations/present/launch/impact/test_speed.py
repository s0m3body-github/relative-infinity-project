import unittest
import numpy as np
from simulator.present.field import profile
from .refine import contour
from .speed_study import flash, model, identify


class Cancellation(unittest.TestCase):
    def test_selects_material(self):
        for v in (-.33,.33):
            for u in (.9,1.):
                n=32
                t=np.arange(10*n+1)/n
                x=np.arange(-10*n,10*n+1)/n
                edges,a=contour(profile(x,t[:,None],v,u,.4),n)
                for s in (.9,1.):
                    z=flash(edges,a,n,1,s)
                    w=edges[n,1]-edges[n,0]
                    rate=(.84*(1-(v/u)**2))**.5
                    self.assertAlmostEqual(z[-1],model(v,w,rate,u,s),delta=1e-6)
                    self.assertAlmostEqual(identify(v,w,rate,s,z[-1]),u,delta=1e-6)
                    if u==s:
                        self.assertAlmostEqual(z[-1],0.,delta=1e-6)

    def test_stationary(self):
        self.assertIsNone(identify(0.,3.,1.,.9,0.))
