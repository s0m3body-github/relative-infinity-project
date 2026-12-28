"""Local strategies before and after averaging over permutations of sites."""
import unittest
from fractions import Fraction as F
from . import faces


class Tables(unittest.TestCase):
    def test_vertices(self):
        self.assertEqual(len(faces.TABLES), 64)
        self.assertEqual(len(faces.POINTS), 20)
        self.assertIn((1, 3, 3, 3, 6, 3, 1, 3), faces.POINTS)
        self.assertTrue(all(abs(p[6]-p[7]) == 2 for p in faces.POINTS))

    def test_moments(self):
        self.assertEqual(faces.point(0, 1), (1, 0, 0, 0, 0, 0, 1, -3))
        self.assertEqual(faces.point(1, 0), (1, 3, 3, 3, 6, 3, 1, 3))
        self.assertTrue(faces.local_certificate(F(1), F(0)))
        self.assertTrue(faces.local_certificate(F(0), F(1, 2)))
        self.assertFalse(faces.local_certificate(F(0), F(1)))

    def test_orientation(self):
        self.assertEqual(faces.bound((2,0,0,0,0,0,-1,1)), (2,0,0,2,-4))
