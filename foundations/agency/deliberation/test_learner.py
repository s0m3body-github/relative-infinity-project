"""Forecasts for two orders of the same learning step."""
from itertools import product
import math
import unittest

from . import learner as lab


class Monitor(unittest.TestCase):
    def test_orders(self):
        for weights in product((.5, 2.), repeat=4):
            for x, reports in ((lab.ANCHOR, (0, 1)), (lab.REVERSE, (1, 0)),
                               ((1., 1.), (0, 0)), ((-1., -1.), (0, 0))):
                a, b = [lab.step(weights, x, order) for order in (0, 1)]
                self.assertEqual((a.report, b.report), reports)
                self.assertEqual(a.logit, b.logit)
                self.assertEqual(a.feature, b.feature)
                self.assertEqual(a.final, b.final)
                for target in (0, 1):
                    self.assertEqual(lab.learn(weights, x, a, target),
                                     lab.learn(weights, x, b, target))

    def test_backprop(self):
        x = (1.2, -.8)
        w = (1.3, .7, 1., 1.5)
        for y in (0, 1):
            delta = lab.learn(w, x, lab.step(w, x, 1), y)
            for i in range(4):
                def loss(h):
                    test = tuple(v + h*(i == j) for j, v in enumerate(w))
                    z = lab.step(test, x, 0).logit
                    return math.log1p(math.exp(z)) - y*z
                for step in (1e-4, 1e-5, 1e-6):
                    self.assertAlmostEqual((w[i]-delta[i])/lab.RATE,
                                           (loss(step)-loss(-step))/(2*step), places=8)

    def test_display_replacement(self):
        w = (1.,)*4
        for order, goal, u in product((0, 1), repeat=3):
            view = lab.step(w, lab.ANCHOR, order)
            raw = lab.direct(view, order)
            self.assertEqual(raw, view.report)
            before = lab.choose(view.report, goal, u)
            after = lab.choose(1-view.report, goal, u)
            self.assertEqual(before, u & (order ^ goal))
            self.assertEqual(before ^ after, u)
            self.assertEqual(lab.direct(view._replace(report=1-view.report), order), raw)

    def test_learning(self):
        self.assertEqual(lab.cohort(0)["flags"], [])
