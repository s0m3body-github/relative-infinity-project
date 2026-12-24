"""Tests of the unrestricted edge balances, using the vacuum-wave study environment."""

import unittest

from . import field_limit


class CurvatureTests(unittest.TestCase):
    def test_spherical_vacuum_is_selected_on_both_tilts(self):
        for tilt in (1, -1):
            with self.subTest(tilt=tilt):
                result = field_limit.audit(tilt)
                self.assertEqual(result["spherical_equations"],
                                 [[0, 0, 2, 1], [0, 2, 0, -1], [1, 1, -1, 0]])
                self.assertEqual(result["spherical_vacuum"], [-2, 1, -1, 2])
                self.assertTrue(result["all_curvatures_match"])
                self.assertTrue(result["all_corrected_vacuum_edges_vanish"])

