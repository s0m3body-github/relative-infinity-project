from fractions import Fraction as F
import unittest

from . import learn as l


class Calibration(unittest.TestCase):
    def test_blind_target(self):
        for x in (F(0), F(3,4), F(1)):
            self.assertEqual(l.signal("task", x), (1+x*x)/2)
            self.assertEqual(l.signal("optional", x), (1+x)/2)
            for mode in l.MODES:
                self.assertEqual(l.signal(mode, x, shuffled=True), F(1,2))
                self.assertEqual(l.solve(mode, 8, x, shuffled=True), l.solve(mode, 0, x))

    def test_one_life(self):
        baseline, direct = l.solve("task", 0, 0)
        value, tree = l.solve("task", 1, 0)
        self.assertEqual(baseline, F(115229, 262144))
        self.assertGreater(value, baseline)
        self.assertEqual((direct[0], tree[0][0], tree[1][0]), ("test", "skip", "test"))
        self.assertLess(l.forward(tree, "task", F(3,4), 1)[0], baseline)

    def test_transfer(self):
        baseline = (F(7,16), ("skip-send", F(7,16), F(0)))
        self.assertEqual(l.solve("optional", 5, 0), baseline)
        value, tree = l.solve("optional", 6, 0)
        self.assertGreater(value, baseline[0])
        for _ in range(6):
            self.assertEqual(tree[0][0], "skip-send")
            tree = tree[1]
        self.assertEqual(tree[0], "test-send")
        self.assertEqual(l.solve("optional", 8, F(1,10)), baseline)

    def test_prior_frozen(self):
        for mode in l.MODES:
            risk = F(1,10000)
            v, tree = l.solve(mode, 8, risk)
            self.assertEqual(v, sum(l.forward(tree, mode, x, risk)[0]
                                    for x in l.regimes(mode))/2)
            self.assertGreaterEqual(v, l.solve(mode, 0, 0)[0])
