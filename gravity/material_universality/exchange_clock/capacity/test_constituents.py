import unittest

import numpy as np
from . import constituents as m
from . import boost as b


class Constituents(unittest.TestCase):
    def test_normalization(self):
        for role in m.BINDING:
            coef = m.charges(.002, np.ones((1,1)), role, "split", "inertia")
            self.assertEqual(coef, (0.,0.,0.))
        for law in m.LAWS:
            z = m.read(.0, np.ones((1,1)), "unit","split",law)
            for row in z.values():
                self.assertEqual(row["nominal"]["predicted"],0.)
                self.assertTrue(row["nominal"]["pass"])
        with self.assertRaises(ValueError):
            m.reduce([])

    def test_isotope_contrast(self):
        k = b.kernel(np.ones(1))
        for law in ("phase","compensated"):
            h = .00031
            for role in m.BINDING:
                d = m.BINDING[role]
                delta = lambda x: (1-m.LAWS[law])*b.delta(b.angle(h*x,k),k)
                def anomaly(a):
                    mass = b.masses["Rb"+str(a)]
                    bare = (a-37)*b.NEUTRON+37*(m.P+m.E)
                    return ((a-37)*b.NEUTRON*delta(b.NEUTRON)+37*(
                          m.P*delta(m.P)+m.E*delta(m.E))+(mass-bare)*delta(d))/mass
                x,y = anomaly(85),anomaly(87)
                result = m.read(h,k,role,"split",law)["Rb85-Rb87"]
                truth = (x-y)*1.e12/(1+(x+y)/2)
                self.assertLessEqual(result["low"]["predicted"],truth+1.e-10)
                self.assertGreaterEqual(result["high"]["predicted"],truth-1.e-10)
                self.assertAlmostEqual(result["nominal"]["predicted"],(x-y)*1.e12,delta=1.e-10)
        self.assertAlmostEqual(m.charges(.003,k,"neutron","split","phase")[1],0.)
        x = m.read(.002,k,"unit","split","phase")
        y = m.read(.002,k,"unit","split","compensated")
        for key in x:
            self.assertAlmostEqual(2*x[key]["nominal"]["predicted"],y[key]["nominal"]["predicted"])
