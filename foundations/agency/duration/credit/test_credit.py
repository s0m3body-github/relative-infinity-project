"""Independent finite encoders, brute force corners and censoring controls."""

from itertools import permutations, product
from math import dist, exp, fsum, prod
import unittest

from . import prefix, witness
from ..sequence.trials import Trial


def direct(target, report, options, mean):
    out = []
    for c, s in product((0.4, 0.7, 1), (0.1, 0.2, 0.4)):

        def mass(x):
            z = tuple(mean + c * (v - mean) for v in x)
            return exp(-dist(z, report) ** 2 / (2 * (mean * s) ** 2))

        out.append(mass(target) / fsum(map(mass, options)))
    return out


class Witness(unittest.TestCase):
    def setUp(self):
        self.x = prefix.nominal()
        self.mean = fsum(map(sum, self.x.values())) / 54
        self.options = list(self.x.values())[4:13]

    def test_normalization_and_timing_corners(self):
        y = (0.41, 0.63, 0.61)
        credit = [
            witness.credit(i, y, self.options, self.mean)
            for i in range(len(self.options))
        ]
        for v in map(sum, zip(*credit)):
            self.assertAlmostEqual(v, 1, places=12)
        for i in (0, 5, 8):
            grid = []
            for e in product((-0.02, 0, 0.02), repeat=4):
                z = tuple(v + b - a for v, a, b in zip(y, e, e[1:]))
                grid.append(direct(self.options[i], z, self.options, self.mean))
            for a, b in zip(
                witness.credit(i, y, self.options, self.mean, 20), map(min, zip(*grid))
            ):
                self.assertAlmostEqual(a, b, places=12)

    def test_abstentions(self):
        for y in [(), (0.04, 0.2, 0.4), (0.02, 0.5, 0.5)]:
            self.assertEqual(
                list(witness.credit(0, y, self.options, self.mean, 20)), [0] * 9
            )
        self.assertEqual(witness.factor(0, 18, 18, 2, 0.75), 0.25)
        self.assertEqual(witness.factor(0, 2, 18, 2, 0.75), 1)
        self.assertLess(
            witness.factor(0.7, 12, 18, 2, 0.5, 0.05),
            witness.factor(0.7, 12, 18, 2, 0.5),
        )

    def test_best_of_two_on_every_schedule(self):
        # Even if the encoder chooses the better prototype for every true label,
        # the average product on a fresh shuffle cannot exceed one.
        items = self.options[:5]
        for c in (0, 4, 8):
            products = []
            for order in permutations(items):
                f = 1
                for j, target in enumerate(order):
                    q = max(
                        direct(target, y, order[j:], self.mean)[c]
                        for y in (items[0], items[-1])
                    )
                    f *= witness.factor(q, 5 - j, 5, 2, 0.75)
                products.append(f)
            self.assertLessEqual(fsum(products) / len(products), 1 + 1e-12)

    def test_pair_selection_at_every_history(self):
        # Enumerate every allocation to the two outputs in a four-item task.
        items = self.options[:4]
        q = [[direct(x, y, items, self.mean)[2] for y in items] for x in items]
        best = max(
            sum(q[k][pair[t]] for k, t in enumerate(bits))
            for bits in product(range(2), repeat=4)
            for pair in product(range(4), repeat=2)
        )
        self.assertLessEqual(best, 2 + 1e-12)

    def test_charge_gaps_and_unusable_blocks(self):
        lost = prefix.Block((), "lost")
        gap = prefix.Block((), "gap")
        rows = [Trial(k, x, x, "ok") for k, x in self.x.items()]
        for status in ("full", "gap"):
            self.assertGreater(
                witness.person([prefix.Block(tuple(rows), status)], self.x)["two"], 1
            )
        a = witness.person([gap], self.x)
        self.assertAlmostEqual(a["two"], 0.5)
        self.assertEqual(a["all_lost"], witness.person([lost], self.x)["two"])
        self.assertAlmostEqual(
            a["all_lost"],
            sum(
                prod(witness.factor(0, r, 18, 2, b) for r in range(1, 19))
                for b in (0.25, 0.5, 0.75)
            )
            / 3,
        )

    def test_known_information(self):
        for mode, groups, width in [("joint", 1, 18), ("order", 3, 6), ("scale", 6, 3)]:
            g = witness.grouped(self.x, mode)
            self.assertEqual(len(g), groups)
            self.assertTrue(all(len(v) == width for v in g.values()))

    def test_dilution_of_one_extreme_result(self):
        a = witness.summary([0, 5, 6, 300])
        self.assertEqual(a["exceptions"], 1)
        self.assertEqual(a["median"], 5.5)
        self.assertAlmostEqual(a["without_max"], 11 / 3)
        self.assertEqual(witness.summary([59, 59])["exceptions"], 0)
        self.assertEqual(witness.summary([60, 60])["exceptions"], 2)
