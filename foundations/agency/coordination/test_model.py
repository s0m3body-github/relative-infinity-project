"""Hold the same table within a replay. Score delivered bits separately."""
import unittest
from fractions import Fraction as F
from . import model as m


class Dependence(unittest.TestCase):
    def test_return_and_bypass(self):
        for d in (4, 10):
            ordinary = [m.loop(d, mode, False) for mode in m.MODES]
            self.assertTrue(all(r["counts"] == ordinary[0]["counts"] for r in ordinary))
            changed = [m.loop(d, mode, True) for mode in m.MODES]
            self.assertEqual([x["correct"] for x in changed],
                             ["7/8", "1/2", "1/2", "7/8", "1/8"])
            self.assertEqual({x["time"] for x in changed}, {2*d+1})
            self.assertEqual(changed[0]["counts"], changed[-1]["counts"])
            self.assertEqual(changed[0]["counts"], changed[-2]["counts"])
            self.assertTrue(all(x["fair_pairs"] for x in changed+ordinary))

    def test_small_cubes(self):
        for n in (2, 3):
            rows = m.census(n)
            self.assertEqual(rows["tables"], 2**(2**n))
            self.assertEqual(rows["mismatches"], 0)
            for k, d in rows["lower"]:
                a = abs(F(k))
                limit = max(a/2, (3*a-1)/2) if n == 2 else max(0, 2*a-1)
                self.assertEqual(F(d), limit)
        self.assertIn(["1/2", "1/4"], m.census(2)["lower"])
        self.assertIn(["1/2", "0"], m.census(3)["lower"])

    def test_query_depth(self):
        for n in range(1, 7):
            r = m.replay(n)
            self.assertEqual(r["probes"], n+n%2)
            self.assertEqual(r["margin_errors"], 0)
            self.assertGreater(F(r["gap"]), 0)
        self.assertEqual(m.replay(1)["probes"], 2)
        self.assertEqual(m.replay(2)["probes"], 2)

    def test_first_correlations(self):
        for n, low in ((2, "1/4"), (3, "0")):
            first, second = m.matched(n)
            self.assertEqual(first["response_counts"], second["response_counts"])
            self.assertEqual(first["full"], low)
            self.assertEqual(second["full"], "1")
            self.assertEqual(first["success"], "3/4")
            self.assertEqual(second["success"], "3/4")
