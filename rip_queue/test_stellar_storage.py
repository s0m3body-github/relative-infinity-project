import unittest
from .stellar_storage import stored_share


class FrequencyResponse(unittest.TestCase):
    def test_passive_complement_and_invariant_under_relabelling_the_two_stars(self):
        for q in (0.3, 1, 2):
            lo = stored_share("slow", 0.25, q, (0.1, 0.3), (6.0, 14.0))
            hi = stored_share("fast", 0.25, q, (0.1, 0.3), (6.0, 14.0))
            self.assertGreater(lo, 0)
            self.assertGreater(hi, 0)
            self.assertAlmostEqual(lo + hi, 0.25)
            self.assertAlmostEqual(
                lo, stored_share("slow", 0.25, 1 / q, (0.3, 0.1), (14.0, 6.0))
            )
        self.assertAlmostEqual(stored_share("slow", 0.25, 1, (0, 0), (1, 1)), 0.25)
        self.assertEqual(stored_share("fast", 0.25, 1, (0, 0), (1, 1)), 0)
        self.assertEqual(stored_share("constant", 0.25, 1, (1, 1), (200, 200)), 0.25)
