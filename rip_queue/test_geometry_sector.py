"""Find the angular sector responsible for the loss using complex exit amplitudes."""

import unittest
from . import geometry_sector as g


class Sector(unittest.TestCase):
    def test_choice(self):
        self.assertEqual(g.rule([309, 188, 0.004, 0.0, -0.17]), 59516)
        self.assertEqual(g.gd.gp.rp.LAWS[188], (1, 1, 1, 1, 2, 2))
