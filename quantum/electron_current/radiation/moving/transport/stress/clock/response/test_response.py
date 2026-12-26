"""Signed controls written against the supplied predictions."""
import unittest
from flint import arb, ctx
from . import certificate as c, source, receiver


class Response(unittest.TestCase):
    def setUp(self):
        old = ctx.prec
        self.addCleanup(setattr, ctx, "prec", old)
        ctx.prec = 160

    def test_equal_and_blind(self):
        rows = c.levels("0.80")
        for r, m in zip(rows, ("1.596143325919", "1.596288863412")):
            self.assertTrue(abs(r.mass-arb(m)) < arb("1e-10"))
            self.assertTrue(r.x.overlaps(r.y))
        for u, v in ((1, 0), (0, 1), (2, -3), (-7, 9)):
            self.assertTrue(abs(c.density(rows, u, v)+arb("2.7546906735")) < arb("1e-8"))
        self.assertRaises(ValueError, c.density, rows, 1, -1)
        self.assertRaises(ValueError, c.density, [rows[0], rows[0]], 1, 0)
        self.assertTrue(c.ratio(rows, [r.mass for r in rows]).overlaps(arb(1)))

    def test_signed_optimum(self):
        families = [c.levels(a) for a in c.MASSES]
        for j, target in enumerate((".0851367565", ".0848761131")):
            gap, weights, residuals = c.optimum([row[j] for row in families])
            self.assertTrue(abs(gap-arb(target)) < arb("1e-9"))
            self.assertTrue(weights[0]*weights[1] < 0)
            for x in residuals:
                self.assertTrue(abs(x).overlaps(gap))
        self.assertRaises(ValueError, c.optimum, [families[-1][0]]*3)

    def test_binding_and_rank(self):
        families = [c.levels(a) for a in c.MASSES]
        matrix = c.response_matrix(families[:2])
        self.assertTrue(abs(matrix.det()+arb(".02101780434")) < arb("1e-8"))
        other = c.response_matrix(families[::2])
        self.assertTrue(abs(other.det()+arb(".12220067867")) < arb("1e-8"))
        lo, hi = families[2]
        self.assertTrue(abs(lo.x/hi.x-arb("1.0003423984")) < arb("1e-9"))
        for levels in families:
            for r in levels:
                self.assertTrue(sum(r.row[:3]).overlaps(arb(1)))
                self.assertTrue(r.row[2] < 0)

    def test_source_rows(self):
        u = source.limits()
        for row in u["ratios"]:
            for x, target in zip(row, (-15.00816609, -35.29405945)):
                self.assertAlmostEqual(x, target, delta=1e-6)
        self.assertRaises(ValueError, source.ratio, [1., 1.1], [0., 0.])
        more = source.limits(3)
        for row in more["ratios"]:
            self.assertAlmostEqual(row[-1], -171.48889, delta=.0001)

    def test_read_only_the_register(self):
        from math import pi
        self.assertAlmostEqual(receiver.phase([1., .5, 0., .5], [.5, 1., .5, 0.]), pi/2)
        self.assertRaises(ValueError, receiver.phase, [.5]*4, [.5]*4)
        control = receiver.inactive()
        self.assertFalse(control["flags"])
