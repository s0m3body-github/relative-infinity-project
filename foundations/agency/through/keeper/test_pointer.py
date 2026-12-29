from math import sqrt,sin,cos
from unittest import TestCase
from .pointer import angle, density, expected, rotor, instrument, path


class Accumulation(TestCase):
    def test_ceiling(self):
        for v in (.2,.5,.7,1.):
            for n in (1,2,7,16):
                phi = angle(n,v)
                ref = (cos(phi)+1j*v*sin(phi))**n
                self.assertAlmostEqual(density(v,1,n,phi),ref.imag)
                self.assertAlmostEqual(expected(v,1,n,phi),ref.imag)
        self.assertGreater(density(.7,1,16,angle(16,.7)),14/17)

    def test_reset(self):
        for x in (0.,.5,.9,1.):
            measured = density(.7,x,8,.35,strength=1.)
            self.assertAlmostEqual(measured,.7*sin(.35)*(x*cos(.35))**7)
            if x:
                self.assertGreater(measured,0.)
            self.assertAlmostEqual(expected(.7,x,8,.35,key=0),0.)
        self.assertAlmostEqual(rotor(.7,1,1,4,1),.7)
        self.assertAlmostEqual(rotor(.7,1,8,4,0),0.)

    def test_conditional(self):
        for s in (-1,1):
            for a in (.1,.8,1.):
                for b in (-1.,1.):
                    p,x,z = instrument(.6,b*.8,s,a)
                    self.assertAlmostEqual(p,(1+s*a*.6)/2)
                    self.assertAlmostEqual(x*x+z*z,1.)
        self.assertLess(path(.55,.8,4,.28,.7)["error"],1e-12)
