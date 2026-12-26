"""Check normalization with unequal masses and a second representation of the pole."""
from decimal import Decimal as D, localcontext
import unittest

from . import edges


class EdgeTest(unittest.TestCase):
    def test_derivative_and_normalization(self):
        with localcontext() as ctx:
            ctx.prec = 64
            s,dt = D(".98")**2,D("1e-20")
            slope = (edges.loop(s+dt)[0]-edges.loop(s-dt)[0])/(2*dt)
            self.assertLess(abs(edges.loop(s)[1]-slope), D("1e-30"))
            for k in ("minimal","half","electric"):
                self.assertLess(abs(edges.forms(s,D(0))[k]-1),D("1e-55"))

    def test_zero_and_charge(self):
        with localcontext() as ctx:
            ctx.prec = 64
            row = edges.forms(D(".98")**2,D("2.59951690178"))
            self.assertLess(abs(row["minimal"]),D("1e-12"))
            self.assertGreater(row["half"],D(".08"))
            self.assertGreater(row["electric"],D(".006"))

    def test_clocks_have_distinct_energies(self):
        with localcontext() as ctx:
            ctx.prec = 64
            levels = edges.levels()
            self.assertLess(levels[1]["energy"],levels[0]["energy"])
            self.assertGreater(abs(edges.interval(levels,"minimal")),D("1e-4"))
