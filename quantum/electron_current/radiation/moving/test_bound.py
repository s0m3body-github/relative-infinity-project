"""Falsification tests for the point-ion approximation."""
import unittest
from . import bound as b


class CompositeTest(unittest.TestCase):
    def test_inertia_and_hopping(self):
        for c in (0.,1/6):
            row = b.trial(.5,.02,.125,c,16384)
            self.assertLess(row["plain"]["curvature"],1)
            self.assertGreater(row["L"],0.)
            self.assertAlmostEqual(row["hop"]["curvature"],1/.98,delta=1.e-6)
            self.assertAlmostEqual(row["plain"]["estimate"],row["plain"]["curvature"],delta=1.e-6)

    def test_charge_transport(self):
        row = b.trial(.2,.005,.0625,1/6,16384)
        self.assertEqual(len(row["plain"]["probes"]),3)
        self.assertGreater(abs(row["hop"]["probes"][0]["bare"]),1.e-6)
        for key in ("plain","hop"):
            for p in row[key]["probes"]:
                self.assertLess(abs(p["defect"]),1.e-10)

    def test_clock_exchange(self):
        a,b1 = [b.trial(t,.005,.125,0.,16384) for t in (.2,.8)]
        r = a["plain"]["states"][-1]
        q = b1["plain"]["states"][-1]
        self.assertAlmostEqual(r["E"],q["E"],delta=1.e-10)
        self.assertAlmostEqual(r["clocks"][0],q["clocks"][1],delta=1.e-10)
        for value in a["plain"]["states"][0]["clocks"]:
            self.assertAlmostEqual(value,1.,delta=1.e-14)
