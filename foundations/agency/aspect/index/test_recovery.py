"""Reduced runs of the silencing study."""
import unittest
from foundations.agency.aspect.index import recovery


class RecoveryTest(unittest.TestCase):
    def test_reduced_runs(self):
        recovery.BURN,recovery.AFTER,recovery.LAGS = 32,64,(16,64)
        out = recovery.run("0.0:1.0:1")
        self.assertTrue(out["second_ring_same"])
        self.assertEqual(len(out["silencing"]["one"]["agreement"]),2)
        self.assertLess(out["silencing"]["one"]["units"][0],1.)
        out = recovery.run("0.3:0.0:1")
        self.assertIsNone(out["second_ring_same"])
        self.assertTrue(0<=out["silencing"]["both"]["agreement"][1]<=1)


if __name__=="__main__":
    unittest.main()
