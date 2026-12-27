"""Forecasts for locally generated histories and their adverse controls."""
from unittest import TestCase
from . import flight as f


class Return(TestCase):
    def test_orders(self):
        for n in (1,2,3):
            row = f.compare(n,1.,1.)
            self.assertFalse(row["flags"])
            self.assertAlmostEqual(row["best"],1-.5*4**(1-n))
            self.assertAlmostEqual(row["order"],.5+.5*(1-4**(1-n))**.5)

    def test_loss(self):
        self.assertAlmostEqual(f.compare(3,0.,0.)["best"],.5)
        self.assertAlmostEqual(f.compare(2,1.,0.)["best"],.75)
        self.assertAlmostEqual(f.compare(2,1.,1.,"fresh")["best"],.5)
        self.assertAlmostEqual(f.compare(2,1.,1.,"frozen")["ordinary"],.875)
