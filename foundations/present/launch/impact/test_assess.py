import unittest
from .assess import bounds, decide, residual, difference


class Judgement(unittest.TestCase):
    def test_intervals(self):
        for s in (-1, 1):
            self.assertTrue(bounds([s*145., s*144., -s*34.], s))
            self.assertFalse(bounds([s*145., s*144., s*34.], s))

    def test_phase_and_direction(self):
        for v in (.0002, -.0002):
            a = (v, 4., .9, -.9*4*v/(1-v*v))
            self.assertAlmostEqual(residual(*a), 0.)
            self.assertEqual(decide([a]*3), "left" if v < 0 else "right")
            self.assertEqual(decide([a, a, (*a[:3], a[3]+.0001)]), "abstain")
        self.assertEqual(decide([(0.,4.,.9,0.)]*3), "abstain")
        self.assertEqual(decide([]), "abstain")

    def test_corruptions(self):
        with self.assertRaises(ValueError):
            difference([["H", 1]], [["T", 1]])
        with self.assertRaises(ValueError):
            difference([["H", 1]], [["H", 1, 2]])
