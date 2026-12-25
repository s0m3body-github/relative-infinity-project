import unittest

from . import renew as r


class Regeneration(unittest.TestCase):
    def test_sine(self):
        for v in (0.,.1,.5,.75,.9,.99,1.):
            self.assertAlmostEqual(r.restore(v),-r.restore(-v))
            self.assertGreaterEqual(r.restore(v),v)
        self.assertEqual(r.restore(0),0.)

    def test_known(self):
        for t,n in zip(r.DELAYS,r.DEPTH):
            self.assertEqual(r.certify(t)["first"],n)

    def test_counterexample(self):
        self.assertLess(r.restore(-.1),-.1)
        self.assertEqual(r.certify(0)["first"],None)
