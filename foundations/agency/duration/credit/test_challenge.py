"""Adversarial deletion and an independent uniform-schedule benchmark."""

from itertools import combinations, permutations
from math import fsum, prod
import unittest

from . import challenge, prefix
from ..sequence.trials import Trial


class ChallengeTest(unittest.TestCase):
    def test_best_replacements(self):
        pay = [(3, 0.5), (0.7, 0.25), (5, 0.5), (0.3, 0.3), (1, 0.6)]
        curve = challenge.replace(pay)
        for k, entry in enumerate(curve):
            best = min(
                prod(v[i in mask] for i, v in enumerate(pay))
                for mask in combinations(range(len(pay)), k)
            )
            self.assertAlmostEqual(best, entry, places=12)

    def test_past_does_not_predict_a_fresh_shuffle(self):
        keys = list(prefix.nominal())[:4] + list(prefix.nominal())[6:8]
        values = [challenge.history(list(p), keys, "full") for p in permutations(keys)]
        for predictions in zip(*values):
            self.assertAlmostEqual(fsum(predictions) / len(predictions), 1.0, places=12)

    def test_cyclic_list_detected(self):
        self.assertGreater(challenge.cycle(), 60)

    def test_zero_on_lost_history(self):
        keys = list(prefix.nominal())
        self.assertEqual(challenge.history([], keys, "lost"), [0] * 24)
        self.assertTrue(all(x <= 1 for x in challenge.history(keys[:1], keys, "gap")))

    def test_no_deletion_matches_base(self):
        from . import witness

        x = prefix.nominal()
        rows = tuple(Trial(key, v, v, "ok") for key, v in x.items())
        p = [prefix.Block(rows, "full"), prefix.Block(rows[:5], "gap")]
        base = witness.person(p, x)
        curve = challenge.curve(p, x, "joint", 0)
        self.assertAlmostEqual(curve[0] / base["two"], 1, places=12)
        self.assertEqual(len(curve), 37)
        self.assertGreater(curve[0], curve[-1])
