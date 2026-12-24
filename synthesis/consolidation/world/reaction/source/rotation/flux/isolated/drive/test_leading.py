"""Check the Taylor terms before interpreting their relative sizes."""
import unittest
import numpy as np
from . import leading as l


class Expansion(unittest.TestCase):
    def test_orders(self):
        for direction in ((1,0,0),(1,1,1),(1,2,3)):
            c = np.array(direction,dtype=float)**2
            c /= c.sum()
            z,a,b,g,shift = l.terms(c)
            for x in (.04,.02):
                p = 4*np.sin(.5*x*np.sqrt(c))**2
                t = p*(1-l.B*p.sum()+p/24)**2
                self.assertLess(abs(t.sum()/x**2-(1-2*l.B*x**2+shift*x**4)),.1*x**6)
                u,v,w = t/t.sum()
                def diff(h):
                    x0,y0,z0 = h
                    return ((1+u*u+v*v+w*w)/4-
                            ((w+u*v)*x0*y0+(v+u*w)*x0*z0+(u+v*w)*y0*z0)/3)
                for f,ref,scale in ((1-p/4,z+a*x**2,x**4),
                                    ((1-p/4)*(1+p/8)**2,z+(b+g)*x**4,x**6)):
                    self.assertLess(abs(diff(f)-ref),.1*scale)

    def test_sphere(self):
        a,b = l.angular(10),l.angular(20)
        np.testing.assert_allclose(a,b,rtol=0.,atol=1.e-14)
        self.assertAlmostEqual(a[0],0.,places=14)
        self.assertGreater(a[1],0.)
        self.assertGreater(a[2],0.)
