"""Reduced run of the two-sided silencing diagnostic."""
import unittest
from foundations.agency.aspect.index import restore


class RestoreTest(unittest.TestCase):
    def test_reduced_run(self):
        restore.BURN,restore.LAGS = 32,(1,16,64)
        for part in ("apart:4.0:1","together:1.0:1"):
            out = restore.run(part)
            self.assertEqual(len(out["silencing"]["one"]["second"]),3)
            self.assertTrue(all(0<=v<=1 for v in out["silencing"]["both"]["first"]+out["silencing"]["one"]["first_with_second"]))


if __name__=="__main__":
    unittest.main()
