"""An analytic polytrope, independent tidal systems and unchanged pulsar inputs."""
import unittest
from math import pi
from . import transfer as t
from . import material as m


class Transfer(unittest.TestCase):
    def test_newtonian_n1(self):
        self.assertAlmostEqual(t.love(1.e-6,pi*pi/3-3),(15-pi*pi)/(2*pi*pi),delta=4.e-6)

    def test_mass_exchange(self):
        for q in (.73,.90,1.):
            a,b = t.masses(q,1.186)
            self.assertAlmostEqual((a*b)**.6/(a+b)**.2,1.186)
            self.assertAlmostEqual(t.binary(a,b,500,700),t.binary(b,a,700,500))
        self.assertAlmostEqual(t.binary(a,b,300,300),300.)

    def test_same_material(self):
        for name in ("early","late","plain"):
            gas = t.gas(name)
            a,b = [t.find(gas,1.418,axis,173.7) for axis in m.AXES]
            self.assertLess(abs(a["km"]-b["km"]),2e-4)
            self.assertAlmostEqual(a["km"],t.ARCHIVE[name]["light"],delta=2e-4)
            h = a["base"]["h"]
            values = [t.tide(gas,h,axis) for axis in m.AXES]
            self.assertLess(abs(values[0]["lambda"]/values[1]["lambda"]-1),5e-5)
            self.assertLess(abs(values[0]["km"]-a["base"]["km"]),2e-4)
            self.assertTrue(0<values[0]["k2"]<.75)
