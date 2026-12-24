"""Test the velocity preparation separately from the pointwise observational criterion."""
import unittest
from . import velocity as m


class Spread(unittest.TestCase):
    def test_preparation(self):
        for law in m.LAWS:
            x,w = m.dist(law)
            self.assertAlmostEqual(float(w.sum()),1.)
            if law!="bias":
                self.assertAlmostEqual(float(w@x),0.)
                self.assertAlmostEqual(float(w@(x*x)),1.)

    def test_raw_angles(self):
        for order in ("wide","upper","lower"):
            r = m.fringe(.089483193,order,0.,64)
            for k,q in r["trials"].items():
                if k!="bias":
                    self.assertLess(abs(q["change"]),r["bound"])
                    self.assertLessEqual(max(q["visibility"]),1+1.e-12)
            self.assertAlmostEqual(r["central"],dict(zip(("wide","upper","lower"),
                    m.phase.arm_phases(.089483193,panels=64)))[order],places=10)

    def test_analytic_guard(self):
        self.assertGreater(m.disk("upper",.38),m.disk("upper",0.))
        self.assertGreater(m.disk("upper",0.),0.)
        self.assertEqual(m.disk("upper",.38,0.),0.)
