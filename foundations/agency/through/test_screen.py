from collections import Counter
from math import log2
from unittest import TestCase

from .screen import signs, loss, evaluate_pair, compare_pairs, summarize, common


class Screen(TestCase):
    def test_block_differences(self):
        self.assertEqual(signs([3,5,4,4,2,3,7,9], [0]*8,2), (0,0,1))
        self.assertEqual(signs([0]*8,[3,5,4,4,2,3,7,9],2), (0,1,0))

    def test_unseen_context_and_half_counts(self):
        train = Counter({(0,0):3, (0,1):1})
        test = Counter({(0,0):2, (1,1):1})
        self.assertAlmostEqual(loss(train,test), 1-2*log2(.7))

    def test_exchange_and_shift(self):
        fronts, backs = common()
        row = evaluate_pair(fronts,backs)
        swapped = evaluate_pair(backs,fronts)
        self.assertEqual(row["score"], swapped["score"])
        self.assertEqual(row["fp"], swapped["pf"])
        self.assertGreater(row["score"], 0)
        z = [(0,)*250, (0,)*250]
        self.assertEqual(evaluate_pair(z,z)["score"], 0)

    def test_sign_ties(self):
        self.assertEqual(compare_pairs([-1,1,0])["p"], 1.)
        self.assertEqual(compare_pairs([1]*5+[-1,0])["p"], 14/64)
        self.assertIsNone(compare_pairs([])["median"])

    def test_aggregate_unlabeled_and_missing(self):
        rows = {"a":{"EC":.2, "EO":.15, "sed1":1, "sed2":2, "sed21":3, "sed22":1},
                "b":{"EC":.1, "EO":.1, "sed1":4, "sed2":1, "sed21":1},
                "c":{"sed1":2, "sed21":2}}
        scores = summarize(rows, {"a.1":"Y","a.2":"N","b.1":"Y","b.2":"N"})
        self.assertEqual(scores["reports"]["paired_differences"],[2])
        self.assertEqual(scores["control_reports"]["paired_differences"],[-1,3])
        self.assertEqual(scores["reports"]["unlabeled"],1)
        self.assertEqual(scores["reports"]["auc"],1)
        self.assertEqual(scores["reports"]["eligible"],2)
        self.assertEqual(scores["ec_minus_sed2"]["positive"],0)
