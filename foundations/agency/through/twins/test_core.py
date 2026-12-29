"""Sharp no-signalling bounds for the bit that actually reaches a selector."""
from unittest import TestCase
from math import sqrt
from .core import endpoints, price, summary, vertices, quantum


class Costs(TestCase):
    def test_vertices(self):
        rows = [summary(t) for t in vertices()]
        self.assertEqual(len(rows),24)
        self.assertEqual(sum(r[0]==4 for r in rows),1)
        self.assertEqual(sum(r[0]==2 for r in rows),8)

    def test_determinism(self):
        self.assertEqual(price(2,0),(0,0))
        self.assertEqual(price(4,.5),(0,0))
        self.assertEqual(price(4,0),(1,1))
        self.assertEqual(price(3,.1)[0],.3)

    def test_boundaries(self):
        for v in (.125,.5,1.):
            for d in (0.,.05,.25,.5):
                row = endpoints(v,d)
                self.assertLess(row["error"],1e-12)

    def test_stronger(self):
        self.assertAlmostEqual(quantum(2*sqrt(2)),1)
        self.assertAlmostEqual(quantum(2),0)
        self.assertGreater(quantum(2.5),.25)
