from collections import Counter
from itertools import permutations
import unittest
from . import partner as p


class Partner(unittest.TestCase):
    def test_tied_assignments(self):
        for x, y in [([1, 2, 3], [0, 0, 1]), ([1, 3, 3, 7], [0, 1, 1, 2]),
                     ([1, 2, 2, 5, 6], [1, 2, 1, 0, 1])]:
            self.assertEqual(p.distribution(x, y), Counter(
                sum(i*j for i, j in zip(x, seq)) for seq in set(permutations(y))))

    def test_tails_and_offset(self):
        data = [(j, x, int(x == 3), 5*x+11*j) for j in (0, 1) for x in (1, 2, 3)]
        row = p.exact(data)
        self.assertAlmostEqual(row["up"], 1/9)
        self.assertEqual(row["down"], 1.)
        self.assertEqual(row["initial8"], 40.)
        self.assertEqual(row["slope8"], 4.)
        self.assertEqual(row["ways"], "9")
        self.assertEqual(p.exact([(0, 1, 1, 3)])["up"], 1.)

    def test_grid(self):
        for target in ("low", "high", "total"):
            for mode in ("full", "omit_item"):
                data = p.sample("both", target, mode, False)
                self.assertLessEqual(len(data), 372)
                self.assertGreater(len(data), 330)
                if target != "total":
                    self.assertTrue(all(k[-1] in range(15, 36) for k, *_ in data))
