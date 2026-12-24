"""Independent cylinder integral checks in the project's NumPy environment."""

import unittest


class SourceMap(unittest.TestCase):
    def test_on_axis_and_reflected_slot(self):
        from .source_map import annulus_axis, cylinder

        for z in (0.008, 0.013, 0.021):
            self.assertAlmostEqual(cylinder(0, z, 0, 48), annulus_axis(z), places=8)
            self.assertAlmostEqual(
                cylinder(0.003, z, 1, 48), cylinder(-0.003, z, -1, 48), places=10
            )
            self.assertLess(cylinder(0, z, 1, 48), annulus_axis(z))
