import unittest
from . import lock, judgment as j


class TestReplacement(unittest.TestCase):
    def test_constant(self):
        pair = j.source("first")[0]
        for x in pair:
            x[:,2] = 3
        for model in ("main","center"):
            self.assertTrue(all(abs(x)<1e-12 for x in lock.fixed(pair,model,4)))

    def test_boundary(self):
        for name in j.NAMES:
            for x in j.source(name)[0]:
                half = len(x)//2
                self.assertEqual(lock.previous(x)[1][0], x[half-2,2])
