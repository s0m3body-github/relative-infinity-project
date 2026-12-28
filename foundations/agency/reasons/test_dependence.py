"""Only earlier signs and private shares reach the local programs."""
import unittest
from . import dependence as d


class Coordination(unittest.TestCase):
    def test_endpoints(self):
        for v in (0., .25, .5, .75, 1.):
            self.assertEqual(d.trial(v,0)["flags"], [])
            for signed in (-1., 0., 1.):
                for keep in (False, True):
                    x = d.compare(d.mask(signed, keep), v)
                    self.assertAlmostEqual(x["tc"], abs(signed))
                    self.assertAlmostEqual(x["score"], signed*(v if keep else .5))
                    self.assertEqual(x["private"], 0.)
                    self.assertEqual(x["B"], 0.)

    def test_idle_share(self):
        x = d.compare(d.mask(1., True), 1.)
        self.assertAlmostEqual(d.redundant(d.mask(1., True)), x["tc"]+2.)
