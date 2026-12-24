import unittest

from . import perturb as p, splitphase as s, ledger as m


class SplitPhase(unittest.TestCase):
    def test_move(self):
        for law in m.f.LAWS:
            z = p.trace(128,.3,2.**-18,law,28,.41,"scalar",reverse=True)
            self.assertLess(z["gauge"],1.e-12)
            r = z["values"]
            self.assertAlmostEqual(r["moving_lift"][0],r["lift"][0],delta=1.e-6)
            self.assertAlmostEqual(r["moving_lift"][-1],r["moving_lift"][0],delta=.001)
            self.assertEqual(r["wraps"][-1],0.)
        with self.assertRaises(ValueError):
            m.reduce([],s.CONFIG)
