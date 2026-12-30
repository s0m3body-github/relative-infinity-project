import unittest
from . import certificate as c
from . import field
from .. import rounded as r


class Certificate(unittest.TestCase):
    def test_rounding(self):
        for mu in ("0.001","0.01","0.05"):
            for n in range(1,9):
                a,b=c.weights(c.F(mu),n)
                q=field.weights(n,field.odd(float(mu)))
                self.assertAlmostEqual(float(a),q["distance"],places=12)
                self.assertAlmostEqual(float(b),q["penalty"],places=12)

    def test_previous(self):
        for j,name in [(0,"plain"),(101,"match")]:
            for i in (0,64,127):
                top=max(c.product(*cuts,0,0) for cuts in c.cells(j,i))
                self.assertEqual(top,r.bound(name,i))
            self.assertLess(max(c.caps(j,0)),r.DESIGNS[name][-1])

    def test_degenerate(self):
        self.assertEqual(c.weights(c.F(0),3),(0,0))
        self.assertEqual(c.specs()["independent/0/0.20"],(0,c.F(1,5),c.F(1,5)))
