"""Decision checks at touching and strictly separated timing intervals."""

import unittest
import numpy as np
from . import profile as p


class Timing(unittest.TestCase):
    def test_survey_membership_and_exact_equality_differ(self):
        # Both enter [8,10] at a shared spin but the two intervals are disjoint.
        self.assertTrue(min(p.timing(9.0, 0.90, 0.05, "shared", 8.0, 10.0, 9.2)) > 0)
        self.assertLess(min(p.timing(9.0, 0.90, 0.05, "overlap", 8.0, 10.0, 9.2)), 0)
        self.assertTrue(min(p.timing(9.0, 0.95, 0.06, "overlap", 8.0, 10.0, 9.2)) > 0)
        self.assertLess(min(p.timing(9.0, 0.95, 0.06, "central", 8.0, 10.0, 9.2)), 0)

    def test_reject_too_narrow_band(self):
        self.assertLess(min(p.timing(8.0, 0.8, 0.4, "shared", 9.0, 9.1, 9.05)), 0)

    def test_equal_rate_at_endpoints(self):
        self.assertEqual(min(p.timing(9.0, 0.875, 0.125, "central", 7.0, 11.0, 9.0)), 0)

    def test_recover_previous_witness(self):
        pair = p.BOUND["winner"]["pair"]
        for item, ok in zip(pair, (False, True)):
            G = item["G"]
            c = p.timing(G, item["p"], item["f"], "central")
            self.assertEqual(bool(np.all(np.array(c) > 0)), ok)
            self.assertEqual(p.certificate(item["state"], "central") is not None, ok)
