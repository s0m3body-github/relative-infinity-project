"""Exact projected and unprojected matter equations on the two tangent stencils."""

import unittest

from gravity.spherical_collapse.field import dust_patch


class DustFieldTests(unittest.TestCase):
    def test_all_sourced_edges_on_both_tilts(self):
        for tilt in (1, -1):
            result = dust_patch(tilt)
            self.assertEqual(result["projected_density"], [6, 0, 0, 0])
            self.assertEqual(result["isotropic_curvatures"], [1, 2])
            self.assertEqual(result["correction_rank"], 5)
            self.assertTrue(result["raw_residual_nonzero"])
            self.assertTrue(result["all_15_balanced"])
