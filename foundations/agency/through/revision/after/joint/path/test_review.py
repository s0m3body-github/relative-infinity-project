import unittest
from . import review as a


class Replay(unittest.TestCase):
    def test_leak(self):
        for name in a.r.DESIGNS:
            y=a.check(name,5,.99,"source")
            self.assertAlmostEqual(y["leak"],y["keep"])
            self.assertAlmostEqual(y["overwrite"],y["keep"]/2)
            self.assertAlmostEqual(y["write"],0.)

    def test_cost(self):
        for w in (3,5,7):
            a.budget("plain",w,.99,"white")
            a.budget("match",w,.99,"source")
