from collections import Counter
from itertools import product
import unittest

from .pair import INPUTS, table, replay, exhaustive, summarize


class Orders(unittest.TestCase):
    def test_move_the_failure(self):
        for fault in INPUTS:
            for coin in (0, 1):
                u, b = table(fault, coin)
                self.assertEqual(
                    [k for k in INPUTS if u[k[0]] ^ b[k[1]] != k[0] * k[1]], [fault]
                )
                for i, y in INPUTS:
                    early, late = replay(u, b, i, y)
                    self.assertEqual(early != late, (i, y) == fault)
                    self.assertEqual(early[0], u[i])
                    self.assertEqual(late[1], b[y])
                    self.assertTrue(all(a ^ s == i * y for a, s in (early, late)))

    def test_all_first_maps(self):
        counts = Counter()
        for first in product(range(2), repeat=4):
            rows = exhaustive(first)
            self.assertEqual(sum(rows.values()), 256)
            self.assertEqual(sum(v for (k, *_), v in rows.items() if not k), 1)
            # A perfect second answer is uniquely determined by the first
            # response and the target parity, in either order.
            misses = sum(first[i] ^ first[2 + y] ^ (i * y) for i, y in INPUTS)
            self.assertEqual(rows[misses, 4, 4], 1)
            counts.update(rows)
        result = summarize(counts)
        self.assertEqual(result["programs"], 4096)
        self.assertEqual(result["insensitive"], 16)
        self.assertEqual(result["perfectBoth"], 16)
        self.assertEqual(result["perfectByChangedSettings"], {"1": 8, "3": 8})
