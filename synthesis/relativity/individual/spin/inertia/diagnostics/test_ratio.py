"""Independent regression checks for the two clocks and ratio inversions."""
import math
import unittest

from . import ratio as r


class Ratio(unittest.TestCase):
    def test_exact_conjunctions(self):
        # Edge-on with omega=0. Integrate time from f=pi/2 to 3pi/2 via Kepler.
        for e in (5.e-5,-5.e-5,1.e-6):
            E=math.acos(e)
            first=E-e*math.sin(E)
            delta=r.P*((2*math.pi-2*first)/(2*math.pi)-.5)
            self.assertAlmostEqual(r.delay(320.,320.,e),delta,delta=2.e-10)
            self.assertGreater(abs(delta-r.P*e/math.pi),1.e-4)

    def test_sign_and_adverse_control(self):
        self.assertAlmostEqual(r.delay(616.9,318.43147),-.2424971261576654,places=10)
        self.assertAlmostEqual(r.delay(616.9,346.33479),-.21982647840040365,places=10)
        self.assertEqual(r.delay(400.,400.),0.)
        css=r.control()
        self.assertAlmostEqual(css["prediction"],.36505059480305746,places=10)
        self.assertAlmostEqual(css["residual"],-1.15,places=10)
        self.assertLess(css["z"],-4.5)
        offset=r.delay(617.,340.)-r.delay(617.,330.)
        self.assertAlmostEqual(r.delay(617.,330.,r.equivalent(offset)),r.delay(617.,340.))

    def test_velocity_only_repair(self):
        for radius in (5,7):
            rec=next(v for v in r.s.RECORDS if v["fold"]=="all" and
                     v["name"]==f"nominal/{radius}/roche")
            a=rec["theta"][9]
            q=r.solutions(rec)
            for law in r.o.LAWS:
                self.assertAlmostEqual(q[law]["rates"][law]["signed"],-9.09,places=8)
                self.assertLess(q[law]["delay"],0.)
                self.assertGreater(q[law]["k2"],rec["k2"])
                self.assertLess(q[law]["k2"],400.)
                self.assertEqual(a,q[law]["k1"])
            self.assertLess(q["prompt"]["k2"],q["transport"]["k2"])
            self.assertLess(q["transport"]["k2"],q["frozen"]["k2"])
            self.assertAlmostEqual(q["original"]["rates"]["prompt"]["signed"],
                r.s.OPTICS[rec["name"],"all"]["cases"]["5"]["prompt"]["signed"],places=9)
