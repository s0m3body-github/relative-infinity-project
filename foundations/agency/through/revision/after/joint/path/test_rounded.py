import unittest
from . import rounded as a


class Rounded(unittest.TestCase):
    def test_cells(self):
        for name in a.DESIGNS:
            self.assertLess(max(a.caps(name)),a.DESIGNS[name][-1])
            for i in (0,1,63,127):
                self.assertLess(a.bound(name,i),a.DESIGNS[name][-1])

    def test_votes(self):
        for width in (1,3,5,7):
            first,pair=a.votes(width)
            self.assertGreater(pair,first*first)
            self.assertGreater(first,0.)

    def test_visibility(self):
        z=a.profile("match",5,.99,"source")
        self.assertGreater(z["score"],z["limit"])
        self.assertIsNotNone(z["n"])
        self.assertIsNone(a.profile("match",5,.99,"readout")["n"])
        self.assertIsNotNone(a.profile("plain",5,.99,"readout")["n"])
