"""Reduced run of the margin study."""
import unittest
from foundations.agency.aspect.index import margin


class MarginTest(unittest.TestCase):
    def test_reduced_run(self):
        margin.BURN,margin.AFTER,margin.LAGS = 32,64,(16,64)
        out = margin.run("2.0:0.0:1")
        self.assertEqual(len(out["silencing"]["one"]["second"]),3)
        self.assertTrue(all(0<=v<=1 for v in out["silencing"]["both"]["first"]))
        self.assertTrue(0<=out["kept_first_ring"]<=8)


if __name__=="__main__":
    unittest.main()
