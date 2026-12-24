from fractions import Fraction as F
import unittest

from . import conditions as d


class Conditions(unittest.TestCase):
    def test_rounding(self):
        self.assertEqual(d.LOW,{"printed":F("9.044"),"rounded":F("9.0425")})
        self.assertEqual(d.NARROW,F("9.066"))

    def test_spin_constraints(self):
        U=d.U
        w=d.tracking(3*U//4,U//4,U//8,F(1))
        self.assertEqual(w, (2*U//3,U//2,0))
        self.assertEqual(d.tracking(U,U//4,U//8,F(1)),(0,0,0))

    def test_velocity_and_chords(self):
        # The direct test covers both speed coordinates, including the exchanged one.
        for state in (d.example()["state"],[.261,.509,.03596,.01319,86.3]):
            x,y,a,b,i=state
            for j,(m,k,rad) in enumerate(((x,y,a),(y,x,b))):
                nominal=d.h.velocity(m,k,i)
                M,R=d.I(F(m)),d.I(F(rad))
                speed=d.e.velocity(M,d.I(F(k)))
                self.assertLess(float(speed.low),nominal)
                self.assertGreater(float(speed.high),nominal)
                p,q,_=d.envelope(j,M.a,M.b,R.a,R.b)
                re,im=d.c.e.phasors(d.h.frequency(M,R),d.r.c.orbits.ECLIPSE[j])
                self.assertGreaterEqual(p,max(-re.a,re.b))
                self.assertGreaterEqual(q,max(-im.a,im.b))
