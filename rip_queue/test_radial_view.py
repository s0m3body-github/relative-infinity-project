"""Graphic scales and linked-angle reference points."""

import unittest
from . import radial_view as v


class View(unittest.TestCase):
    def test_bands(self):
        self.assertEqual(v.grade(0.464, 40), True)
        self.assertEqual(v.grade(0.00183, 80), True)
        self.assertEqual(v.grade(0.00184, 80), False)

    def test_control(self):
        y = v.series("H4")
        self.assertAlmostEqual(y["forty"][200], 0.472052044367, places=10)
        self.assertAlmostEqual(y["eighty"][200], 0.00182994044, places=10)
        self.assertEqual(len(y["forty"]), 401)
