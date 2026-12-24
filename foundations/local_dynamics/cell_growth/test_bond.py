"""A distant choice must be hidden in every available local reading."""
import unittest
import math
from . import bond

class PairTests(unittest.TestCase):
    def test_square_probe(self):
        self.assertAlmostEqual(bond.expected(0,1)["effort"],.5)
        self.assertAlmostEqual(bond.expected(math.pi/2,1)["effort"],.25)
        self.assertAlmostEqual(bond.expected(0,0)["effort"],1/3)
        self.assertAlmostEqual(bond.expected(math.pi/4,1)["effort"],
                               bond.expected(3*math.pi/4,1)["effort"])
        self.assertAlmostEqual(bond.expected(math.pi/4,1)["product"],math.sqrt(.5))
        self.assertAlmostEqual(bond.expected(math.pi/4,0)["product"],.5)

    def test_independent_calibration(self):
        table=bond.detectors()
        self.assertEqual(table["delft"]["observed"],237)
        self.assertAlmostEqual(table["delft"]["shared"]["predicted"],240)
        self.assertEqual(sum(len(x["held"]) for x in table["ions"].values()),30)
        self.assertGreater(table["delft"]["history"]["required_gain"],1)
        self.assertTrue(all(max(c["gain"] for c in r["models"].values())<=1
                            for r in table["ions"].values()))

    def test_common_source(self):
        r=bond.block("perpendicular","full","0",size=32768)
        self.assertAlmostEqual(r["effort"],.25,delta=.012)
        self.assertAlmostEqual(r["balanced"],1/3,delta=.012)
        self.assertAlmostEqual(r["product"],0.,delta=.03)
        self.assertAlmostEqual(r["outcome"],0.,delta=.03)
        self.assertAlmostEqual(r["selected"],.5,delta=.02)
        self.assertGreater(r["load_probe"],.5)
