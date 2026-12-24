"""Round trips that do not use a measured response to change the law."""
import unittest
from . import more as m, readings as r


class Shared(unittest.TestCase):
    def test_inversion_and_forward_source(self):
        for q in (.25,.4,1.3):
            orbit = m.invert(390,q,2.e-11)
            self.assertAlmostEqual(orbit.m2/orbit.m1,q)
            self.assertAlmostEqual(-1.e11*orbit.rate(),2)
        for q,d in ((0.,1.e-10),(.1,-2.e-11)):
            with self.assertRaises(ValueError):
                m.invert(390,q,d)

    def test_projected_orbit_is_independent_of_gr_column(self):
        nominal = m.projected(m.b.AXES)
        self.assertTrue(-1.3<nominal<-1.2)
        lo,hi = m.b.double_endpoints()
        self.assertLess(m.projected(hi),nominal)
        self.assertLess(nominal,m.projected(lo))

    def test_quarter_compares_like_with_like(self):
        row = r.registered("ideal",r.circular.r.CASE)
        values,ok,details = r.read(row["case"],row)
        self.assertTrue(ok)
        self.assertAlmostEqual(values[0],row["comparison"]["points"][0]["standard"])
        self.assertGreater(abs(values[0]-details["example"]),.5)
        self.assertNotEqual(details["central"],details["example"])

    def test_weak_expansion(self):
        self.assertEqual(m.current(),4)
        self.assertEqual(m.fall(),0)
        self.assertAlmostEqual(m.shapiro(.172,11.70,.0002867881),
                               m.inc.forecast(.172)["h3_ns"])
