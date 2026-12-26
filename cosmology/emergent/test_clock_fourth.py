"""Frozen comparisons and adverse controls for the fourth clock coefficient."""
import json
from pathlib import Path
import unittest

from flint import arb, ctx
from . import clock_fourth as f
from .clock_sidebands import driven


class FourthOrder(unittest.TestCase):
    def setUp(self):
        old = ctx.prec
        self.addCleanup(setattr, ctx, "prec", old)
        ctx.prec = 144

    def test_exact_partner_and_rounded_control(self):
        a = arb("0.6")
        b = f.partner(a)
        self.assertTrue(abs(b-arb("1.2987749538375276822")) < arb("1e-19"))
        self.assertTrue(f.tidal(b).overlaps(f.tidal(a)))
        self.assertTrue(f.tidal(arb("1.29877495384")) < f.tidal(a))
        self.assertTrue(f.tidal(arb("1.30")) < f.tidal(a))

    def test_signed_temporal_and_mixed_against_original_solver(self):
        data = json.loads(Path(__file__).with_name("moment_response_results.json").read_bytes())
        for key, x, y in (("base", ".6", ".85"), ("matched", ".6", "1.29877495384"),
                          ("near", ".6", "1.30"), ("other", ".50", "1")):
            with self.subTest(pair=key):
                a, b = arb(x), arb(y)
                A = f.temporal(b)-f.temporal(a)
                J = f.spatial(b)-f.spatial(a)
                for size in ("192", "384"):
                    old = data["spectra"][key+"_"+size]["0.001"]["coeff"]
                    for name, value in (("temporal4", A), ("spatial4", J), ("mixed", -A-J)):
                        self.assertAlmostEqual(float(value), old[name], delta=2e-8)

    def test_order_and_non_null_slope(self):
        a = arb("0.60")
        b = f.partner(a)
        A = f.temporal(b)-f.temporal(a)
        J = f.spatial(b)-f.spatial(a)
        self.assertTrue(0 < J < A)
        self.assertTrue(abs((J/A).sqrt()-arb(".26595975542543217")) < arb("1e-15"))
        self.assertTrue(f.force(arb("1.30")) < f.force(b) < f.force(arb(".85")) < f.force(a))

    def test_uniform_diagonal_and_off_diagonal(self):
        for a in (.6, .85, 1.30):
            self.assertAlmostEqual(driven(a, .04, .04).real, 1, delta=2e-10)
        pair = lambda q: driven(1.29877495384, q*.08, .08)-driven(.6, q*.08, .08)
        self.assertAlmostEqual(pair(.2659597554).real, -7.03572784e-7, delta=3e-10)
        self.assertLess(pair(.24).real * pair(.29).real, 0)
        self.assertRaises(ValueError, driven, .60, 0, .1)
        self.assertRaises(ValueError, driven, .60, .2, .1)

    def test_nonphysical_inputs(self):
        for a in (arb(0), arb.pi()/2, arb(-1)):
            self.assertRaises(ValueError, f.temporal, a)
        self.assertRaises(ValueError, f.force, arb("0.006"))
        self.assertRaises(ValueError, f.partner, arb("1.3"))
