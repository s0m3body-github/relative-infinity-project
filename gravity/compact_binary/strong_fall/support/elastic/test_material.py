"""Gate multiplicity, pressure, transport, and an independent TOV control."""
from fractions import Fraction as F
import math
import unittest
from .. import layers,laws,links
from . import matter as m

class MaterialTests(unittest.TestCase):
    def test_ring_counts(self):
        for k in (2,4,8,16,32):
            name="ring"+str(k)
            self.assertEqual(laws.pieces(name),(64,k))
            for u in (.1,.5,.75):
                f,h,a,b=laws.field(name,u)
                self.assertAlmostEqual(f*h,(1-(u/128)**2)**k,13)
                self.assertAlmostEqual(links.rates(name,6,u)["speed"],f/h,13)
                self.assertAlmostEqual(links.rates(name,6,u)["clock"],laws.field("once64",u)[0])
            self.assertLess(laws.direct_error(name),2.e-12)

    def test_support_sign(self):
        for k in ("once1","once64","ring2","every64","fixed64"):
            layer=layers.exact(k,[2],[F(1,5)],"volume")
            n,j=laws.pieces(k)
            self.assertEqual(layer["work"]/layer["charge"]-1,F(j-1,400*n*n))

    def test_thermodynamic_derivative(self):
        for material in m.MATERIALS:
            for x in (.035,.15,.65,1.3):
                a=m.depth(material,x)
                self.assertAlmostEqual(m.momentum(material,a),x,11)
                e,p=m.gas(material,x)
                self.assertAlmostEqual((e+p)/x**3,math.exp(a),11)
                h=1.e-5*x
                deriv=(m.gas(material,x+h)[0]-m.gas(material,x-h)[0])/(6*h*x*x)
                self.assertAlmostEqual(deriv,math.exp(a),6)
                self.assertGreater(p,0)
                self.assertLess(p,e)

    def test_cold_limit(self):
        for x in (.0001,.001):
            e,p=m.gas("free",x)
            self.assertAlmostEqual(p/(x**5/5),1.,5)
            self.assertAlmostEqual(e/x**3,1.,5)

    def test_control_mass(self):
        # Historic free neutron TOV sequence turns near 0.7 solar masses.
        masses=[m.solve("tov","free",x,"radius")["mass"] for x in (.4,.6,.8,1.,1.4)]
        self.assertTrue(.66<max(masses)<.76)
        self.assertLess(masses[-1],max(masses))

    def test_balance(self):
        for law,gas,x in (("tov","helium",.42),("once1","free",.50),
                          ("ring2","rep2",.45),("limit","helium",.35)):
            a,b=(m.solve(law,gas,x,axis) for axis in m.AXES)
            self.assertAlmostEqual(a["mass"],b["mass"],6)
            self.assertAlmostEqual(a["radius_m"]/b["radius_m"],1.,6)
            if law!="tov":
                for r in (a,b):
                    self.assertLess(abs(r["moment_error"]),2e-8)
                    self.assertLess(abs(r["virial_error"]),2e-8)
                    self.assertAlmostEqual(r["closed"],r["work"],7)
                    self.assertGreater(r["stationary"],r["closed"])
                    self.assertGreater(r["exterior"],0)
                    self.assertGreater(r["material_inertia"],0)
                if law=="limit":
                    self.assertAlmostEqual(a["moment"],1.,13)
