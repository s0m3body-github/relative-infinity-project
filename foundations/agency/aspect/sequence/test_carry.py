import unittest
from itertools import product
from collections import Counter
from math import comb
from . import carry as c


class LagTests(unittest.TestCase):
    def test_mask(self):
        items = [((0, 1, 2), 1, (0, 1, 0)), ((1, 2), 1, (-1, 1)),
                 ((0, 2), 1, (1, 0)), ((0, 1), 0, (0, 1))]
        law = c.hist(items, (1, 1, 1))
        brute = Counter()
        for seq in product((0, 1, 2), (1, 2), (0, 2)):
            if sorted(seq) == [0, 1, 2]:
                brute[sum(score[ix.index(x)] for x, (ix, _, score) in zip(seq, items))] += 1
        self.assertEqual(law, brute)

    def test_interval(self):
        law = Counter({x: comb(10, x) for x in range(11)})
        d = c.summarize(law, 5)
        self.assertAlmostEqual(d["fit"], 1.)
        self.assertAlmostEqual(d["limits"][0]*d["limits"][1], 1.)
        self.assertAlmostEqual(c.summarize(law, 0)["limits"][1], .025**(-.1)-1.)
        self.assertEqual(c.summarize(law, 10)["limits"][1], "infinity")
        self.assertIsNone(c.summarize(Counter({3: 1}), 3)["fit"])

    def test_direction(self):
        y, s = (1, 0, 0), (0, 1, 1)
        self.assertEqual(c.scores(y, s, "previous"), (0, 1, 0))
        self.assertEqual(c.scores(y, s, "next"), (0, 0, 0))
        self.assertEqual(c.scores(y, s, "neighbour"), (0, 1, 0))
        self.assertEqual(c.scores(y, s, "current"), (1, 0, 0))
