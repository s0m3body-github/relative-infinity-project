from dataclasses import replace
from unittest import TestCase

from . import rank
from .readout import Trial


class Direction(TestCase):
    def setUp(self):
        self.x = Trial(1, 1, 'CM', 2, 1, 0, 1000., 300., 200., True, True)
        self.y = replace(self.x, block=2, first=300., second=400., irt=300.)

    def test_conflict(self):
        self.assertEqual(rank.direction(self.x, self.y), -1)
        self.assertEqual(rank.direction(self.y, self.x), 1)
        self.assertEqual(rank.direction(self.x, replace(self.y, first=1000)), 0)
        self.assertEqual(rank.direction(self.x, replace(self.y, first=900)), 0)
        self.assertEqual(rank.direction(self.x, replace(self.y, second=300)), 0)

    def test_controls(self):
        self.assertNotIn('limited', rank.subsets(self.x, replace(self.y, hit1=False), set()))
        self.assertNotIn('limited', rank.subsets(replace(self.x, first=1600), self.y, set()))
        self.assertIn('limited', rank.subsets(replace(self.x, first=1500), self.y, set()))
        self.assertNotIn('adjacent', rank.subsets(self.x, replace(self.y, block=8), set()))

    def test_ranking(self):
        self.assertEqual(rank.credit(-1, 2, 3), 1.)
        self.assertEqual(rank.credit(1, 2, 3), 0.)
        self.assertEqual(rank.credit(-1, 2, 2), .5)

    def test_filter(self):
        import numpy as np
        a = np.zeros((12, 3))
        a[-1, 0] = -20
        self.assertEqual(int(rank.mask(a, np.ones(12, bool), 1, False, 'sim').sum()), 11)
        self.assertEqual(int(rank.mask(a, np.ones(12, bool), 1, True, 'sim').sum()), 12)
