from unittest import TestCase

from gravity.spherical_collapse.exterior.field import dynamic_patch


class DynamicFieldTests(TestCase):
    def test_both_null_directions_and_arbitrary_dust_weyl_curvature(self):
        for tilt in (1, -1):
            result = dynamic_patch(tilt)
            self.assertEqual(
                result["covariant_rows"],
                [
                    [0, 0, 0, -2, 1],
                    [0, 0, -2, 0, 0],
                    [0, -2, 0, 0, -1],
                    [1, -1, 0, 1, 0],
                ],
            )
            self.assertEqual(result["null_plus"], [0, -2, -4, -2, 0])
            self.assertEqual(result["null_minus"], [0, -2, 4, -2, 0])
            self.assertEqual(result["balanced_edges"], 15)
            self.assertEqual(result["corrected_dust_and_weyl_columns"], 2)
