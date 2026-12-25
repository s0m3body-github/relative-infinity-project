import math
import unittest
from . import barrier as b


class Passage(unittest.TestCase):
    def test_entry_to_edge(self):
        for j in (0,7,13):
            for d in (-1.e-6,1.e-6):
                z = b.probe(j,d)
                self.assertEqual(z["flags"],[])
                self.assertEqual(z["fine"]["edge"],1 if d>0 else -1)
                self.assertAlmostEqual(z["coarse"]["time"],z["exact"],places=4)
                self.assertGreater(z["exact"],2/z["speed"])

    def test_top(self):
        self.assertTrue(math.isinf(b.duration(1.,0.)))
        self.assertAlmostEqual(b.duration(1.,-1.),2.)

    def test_approaching_the_limit(self):
        for s in (-1.,1.):
            a,c = [b.probe(5,s*d) for d in (1.e-8,1.e-9)]
            self.assertLess(abs(c["fine"]["time"]-a["fine"]["time"]-c["limit"]),.001)
