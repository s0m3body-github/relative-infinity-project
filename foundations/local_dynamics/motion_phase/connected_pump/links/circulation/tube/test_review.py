"""A reference-only miss has priority over a shared discrepancy."""
import unittest


class Compare(unittest.TestCase):
    def test_signed_categories(self):
        from .review import pair
        q = pair(dict(local=.79, wave=.69), .50, .1)
        self.assertAlmostEqual(q["z"]["local"], 2.9)
        self.assertEqual(q["result"], "reference_only")
        self.assertEqual(pair(dict(local=.1, wave=.25), .5, .1)["result"], "neither")
        self.assertEqual(pair(dict(local=.55, wave=.25), .5, .1)["result"], "local_only")
        self.assertEqual(pair(dict(local=.52, wave=.54), .5, .1)["result"], "both")
