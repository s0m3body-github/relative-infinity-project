"""An instantaneous phase gradient injects momentum but does no work at rest."""
import unittest
import numpy as np
from . import release as r


class Launch(unittest.TestCase):
    def test_equal_impulse(self):
        for d in (0.,1/3,1.):
            a = .60
            x = r.m.grid(36,55)
            for s in (-.4,.4):
                z = r.m.profile(x,a,s,d)
                w = r.m.observe(x,z,d)
                self.assertAlmostEqual(r.impulse(a,s,d),w["P"],places=7)

    def test_unpaid_kick(self):
        coarse = r.run("0","0.60","fast","out","24",coast=6)
        row = r.run("0","0.60","fast","out","48",coast=6)
        self.assertLess(row["balance"],coarse["balance"]/3.)
        self.assertAlmostEqual(row["work"],0.,places=10)
        self.assertLess(row["balance"],1.e-4)
        self.assertGreater(row["required"],.1)
        self.assertLess(row["norm"],1.e-10)

    def test_external_account(self):
        row = r.run("0","0.60","ramp8","out","32",coast=6)
        self.assertGreater(row["work"],.05)
        self.assertLess(row["balance"],.001)
        self.assertLess(row["momentum_error"],.0002)

    def test_closure(self):
        row = r.run("third","0.60","ramp8","back","24",coast=6)
        self.assertLess(abs(row["end"]["P"]),.001)
        self.assertLess(row["norm"],1.e-10)
