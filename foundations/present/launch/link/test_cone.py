import unittest
from .cone_study import evaluate


class ConeTest(unittest.TestCase):
    def test_comparison(self):
        for s in (1,2):
            r=evaluate(f"8_{s}_strict_0")
            self.assertEqual(r["misses"],0)
            self.assertTrue(r["checked"]>0)
            self.assertTrue(r["injected"])
            self.assertGreaterEqual(r["first"],(56-20)*8)
            self.assertGreater(r["peak"],1e-6)
