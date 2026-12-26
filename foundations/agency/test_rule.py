from unittest import TestCase

import numpy as np
from . import rule


class Learn(TestCase):
    def test_six_predictions(self):
        for p, expected in ((.5, (1., .75, .5)), (.75, (1., .8125, .625))):
            for q, f in zip((0, .5, 1), expected, strict=True):
                for c in (0, 1):
                    rho = rule.evolve(p, q, c)
                    self.assertAlmostEqual(rule.fidelity(rho, p), f)
                    self.assertAlmostEqual(rule.memory(rho)[c], 1)
                    self.assertAlmostEqual(rule.action(rho)[c], .75)

    def test_hidden_phase(self):
        phase = rule.evolve(.5, 0, 1, "phase")
        loss = rule.evolve(.5, 1, 1)
        self.assertAlmostEqual(rule.fidelity(phase, .5), rule.fidelity(loss, .5))
        self.assertAlmostEqual(abs(rule.fringe(phase)), 1)
        self.assertAlmostEqual(abs(rule.fringe(loss)), 0)

    def test_rule_cannot_reach_reference(self):
        for c in (0, 1):
            rho = rule.evolve(.75, .25, c)
            data = rule.records(rho)
            self.assertEqual(data.shape, (2, 2, 2, 2, 2))
            self.assertLess(np.max(abs(np.diff(data.sum(axis=(3, 4)), axis=1))), 1e-12)
            self.assertLess(np.max(abs(np.diff(data.sum(axis=2), axis=0))), 1e-12)
            self.assertAlmostEqual(rule.win(rule.records(rule.replace(rho)), c), .5)

    def test_bound(self):
        self.assertEqual(rule.local()["best"], .75)
        self.assertEqual(rule.local()["message"], 1.)
        ideal = rule.evolve(.5, 0, 0)
        self.assertAlmostEqual(rule.win(rule.records(ideal), 0), .5 + 2**-.5 / 2)

    def test_invalid_source(self):
        for p, q in ((1.1, 0), (0, -.01), (0, float("nan"))):
            with self.assertRaises(ValueError):
                rule.evolve(p, q, 1)
