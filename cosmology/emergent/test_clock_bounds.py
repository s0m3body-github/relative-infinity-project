"""Audit the global derivative signs by real moment bounds."""
import unittest
from fractions import Fraction as Q
from . import clock_bounds as b


class RationalChecks(unittest.TestCase):
    def test_signed_products_and_rounding(self):
        x = b.Box(-2, 1)*b.Box(-3, 5)
        self.assertEqual((x.lo, x.hi), (-10, 6))
        self.assertTrue(b.enclose(Q(-1, 3)).lo <= Q(-1, 3) <= b.enclose(Q(-1, 3)).hi)

    def test_trigonometric_limits(self):
        for k, s, w in ((0, 0, 1), (64, 1, 0)):
            _, sx, wx = b.angle(k, k, 64)
            self.assertTrue(sx.lo <= s <= sx.hi)
            self.assertTrue(wx.lo <= w <= wx.hi)

    def test_two_independent_orders(self):
        for h, j in ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1)):
            for w in (0, Q(1, 2), 1):
                old = b.moments(h, j, b.Box(w), 12)
                new = b.moments(h, j, b.Box(w), 24)
                for x, y in zip(old, new):
                    self.assertTrue(x.lo < y.lo < y.hi < x.hi)

    def test_margins_include_arb_point(self):
        from . import clock_fourth as f
        from flint import arb, ctx
        old = ctx.prec
        self.addCleanup(setattr, ctx, "prec", old)
        ctx.prec = 128
        for i in (0, 3, 31, 49, 61, 64):
            direct = f.margins(arb.pi()*i/128)
            bounds = b.margins(i, i, 64, 24)
            for x, y in zip(direct, bounds):
                self.assertTrue(arb(str(y.lo)) < x < arb(str(y.hi)))

    def test_undecided_is_not_positive(self):
        self.assertTrue(b.prove(0, 1, 1, 1)["flags"])
