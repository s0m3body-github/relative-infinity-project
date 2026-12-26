"""Challenges fixed before the new comparisons. No experimental targets are read here."""
from math import sqrt
import unittest

from . import kinematics as kin, links, search


class Comparisons(unittest.TestCase):
    def test_return_and_synchronization(self):
        for v in (0., -.6, .9):
            c = kin.crossing(v)
            self.assertAlmostEqual(c["tick"], sqrt(1-v*v))
            self.assertAlmostEqual(c["rod"], c["tick"])
            self.assertAlmostEqual(c["offset"], -v)
            self.assertAlmostEqual(c["out"], 1.)
            self.assertAlmostEqual(c["back"], 1.)
        flat = kin.crossing(.6, contract=False)
        self.assertAlmostEqual(flat["out"]+flat["back"], 2.5)
        sync = kin.crossing(.6, shift=.01)
        self.assertAlmostEqual(sync["out"] + sync["back"], 2.)
        self.assertNotEqual(sync["out"], 1.)
        with self.assertRaises(ValueError):
            kin.crossing(1.)

    def test_map_preserves_the_counterexample(self):
        fit = search.static_map()
        self.assertEqual(fit["one/inverse"]["beta"], 1.)
        self.assertEqual(fit["checks/harmonic"]["beta"], .75)
        self.assertTrue(fit["one/inverse"]["inside"])
        self.assertFalse(fit["checks/harmonic"]["inside"])
        self.assertEqual(fit["one/inverse"]["bend2_pi"], fit["checks/harmonic"]["bend2_pi"])
        self.assertEqual(fit["one/harmonic"]["bend2_pi"], 3.75)
        self.assertEqual(len(fit["one/harmonic"]["open"]), 8)

    def test_rate_blindness(self):
        nominal = kin.crossing(.6)
        for option in (dict(shift=.01), dict(ruler=.01)):
            v = kin.crossing(.6, **option)
            self.assertEqual(nominal["matter"], v["matter"])
            self.assertNotEqual(nominal["out"], v["out"])

    def test_order_and_topology(self):
        a, b = (.95, -.2), (.15, -.98)
        self.assertEqual(links.pair(a, b, (), 1), (1, -1))
        self.assertEqual(links.pair(a, b, (1,), 1), (1, 1))
        self.assertEqual(links.pair(b, a, (1,), 1), (-1, -1))
        self.assertEqual(links.pair(a, b, (2,), 1), (1, -1))
        self.assertEqual(links.pair(a, b, (2,), 2), (1, 1))
        self.assertEqual(links.pair(a, b, (), 3), (1, 1))
        self.assertEqual(links.pair(a, b, (1, 1), 1, cut=True), (1, 1))
        with self.assertRaises(ValueError):
            links.pair(a, b, (0,), 1)

    def test_resource_comparison_requires_equivalence(self):
        r = search.compare()
        self.assertEqual(r["ordinary"]["dominated"], {"two":["one"]})
        self.assertEqual(r["one_cut"]["dominated"], {})
        self.assertIn("spatial", r["ordinary"]["rejected"])
        self.assertFalse(search.dominates([1, 2, None], [2, 3, 5]))
        self.assertFalse(search.dominates([1, 4], [2, 3]))
        self.assertFalse(search.dominates([1, 2], [1, 2]))

    def test_full_marginals(self):
        results = links.controls()
        self.assertEqual(results["masked"], {"chsh":4, "no_signalling":True})
        self.assertEqual(results["three"], {"mermin":4, "no_signalling":True})
        self.assertAlmostEqual(results["copy_bc_tv"], sqrt(2)-1)
        self.assertAlmostEqual(results["copy_chsh_sum"], 4*sqrt(2))
        # Two locally fair signs can jointly reveal a distant setting.
        bad = {(x,y,z):[(1,r,(-1)**x*r) for r in (-1,1)]
               for x in (0,1) for y in (0,1) for z in (0,1)}
        self.assertFalse(links.no_signalling(bad))
        del bad[0,0,0]
        with self.assertRaises(ValueError):
            links.no_signalling(bad)
