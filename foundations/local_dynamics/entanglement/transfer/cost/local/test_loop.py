"""An unobserved branch and every accessible subset of the local contacts."""
import unittest
from itertools import product
import numpy as np
from . import loop as m


class Tests(unittest.TestCase):
    def test_explicit_loop(self):
        for size in (2,3,4):
            for h in (-1,1):
                for record in product((-1,1),repeat=size):
                    signs = np.array(list(product((-1,1),repeat=size-1)))
                    closure = np.column_stack([signs,h*np.prod(signs,axis=1)])
                    p = np.prod(.5+np.array(record)*(.42-.5-.2*closure),axis=1).mean()
                    self.assertAlmostEqual(m.pattern(h,record,.42,-.2),p)

    def test_spin_history(self):
        for rho in (-1.,-.3,0.,.4,1.):
            for law in ("replace","retain","close"):
                a = m.exact(.75,3,.5,0.,rho,law)
                self.assertAlmostEqual(a["pair"],.75**2*rho if law=="retain" else 0.)
                self.assertAlmostEqual(a["triple"],.75**3*rho if law=="close" else 0.)
                if law=="close":
                    self.assertAlmostEqual(a["tv"],abs(.75**3*rho))

    def test_no_single_or_pair_warning(self):
        for size in (2,3,4,5):
            row = m.exact(.75,size,.42,-.25,1.,"replace")
            self.assertAlmostEqual(row["ordered"],.75*(-.5)**size)
            self.assertAlmostEqual(row["tv"],abs(row["ordered"]))
            self.assertAlmostEqual(row["missing"],0.)
            self.assertAlmostEqual(row["pair"],0.)

    def test_silent_controls(self):
        for v in (0.,.6):
            for law in ("retain","replace","close"):
                a = m.exact(v,5,.5,.0,0.,law)
                self.assertAlmostEqual(a["tv"],0.)
                if not v:
                    self.assertAlmostEqual(m.exact(v,3,.5,.4,1.,law)["tv"],0.)
