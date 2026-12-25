import unittest

from . import separation as s


class Isolation(unittest.TestCase):
    def test_clock_origin(self):
        for early in (0,1):
            shift = s.origin(early)
            self.assertEqual(34-shift,15 if early else 34)
            self.assertEqual((10+shift)-shift,10)

    def test_edges(self):
        self.assertIn(10-s.c.WIDTH,s.EDGES)
        self.assertIn(-5,s.EDGES)
        self.assertIn(16,s.EDGES)
        self.assertLess(-34+2*16,-1)
